/* Apsis Single-Page Web GUI — Auto-TLE + Friendly Inputs + Three.js 3D Orbit Playback */
"use strict";

let primaryMode = "od";        // "od" | "forecast"
let regime = "near-earth";     // "near-earth" | "cislunar"
let obsType = "gnss_od";       // "gnss_od" | "slr_crd" | "mixed_near_earth"
let initSource = "auto_tle";   // "auto_tle" | "manual" | "warm_json"

let catalogData = {};
let cachedSatData = {};
let browseTarget = null;
let browseCwd = ".";
let uploadTarget = null;
let pollTimer = null;
let pollInFlight = false;
let runStarting = false;
let currentLoadedDir = "";
let currentLogLines = [];
let logVerbosity = "verbose";  // "brief" | "verbose"
let lastTlePreview = null;     // { key, state, epoch_utc }
let isAdminUser = false;
let extraJobFields = {};
let lastSigmaPts = [];
let lastTrackPts = [];
let lastMoonPts = [];
let lastTrackSummary = {};
let visibleSigma = { s3d: true, sr: true, st: true, sn: true };

// Client identity & admin token helpers
let _memClientId = "";
function getClientId() {
  try {
    let cid = localStorage.getItem("apsis_client_id");
    if (!cid) {
      cid = "cli_" + Date.now().toString(36) + "_" + Math.random().toString(36).slice(2, 10);
      localStorage.setItem("apsis_client_id", cid);
    }
    return cid;
  } catch {
    if (!_memClientId) _memClientId = "cli_" + Date.now().toString(36) + "_" + Math.random().toString(36).slice(2, 10);
    return _memClientId;
  }
}

function getAdminToken() {
  try { return localStorage.getItem("apsis_admin_token") || ""; } catch { return ""; }
}

function setAdminToken(tok) {
  try {
    if (tok) localStorage.setItem("apsis_admin_token", tok);
    else localStorage.removeItem("apsis_admin_token");
  } catch {}
}

function apiFetch(url, options = {}) {
  const headers = new Headers(options.headers || {});
  headers.set("X-Apsis-Client-Id", getClientId());
  const tok = getAdminToken();
  if (tok) headers.set("X-Apsis-Admin-Token", tok);
  return fetch(url, { ...options, headers });
}

function updateAdminUI() {
  const btn = document.getElementById("adminBtn");
  const logoutBtn = document.getElementById("adminLogoutBtn");
  if (btn) {
    btn.textContent = isAdminUser ? "管理员" : "普通用户";
    btn.style.color = isAdminUser ? "var(--ok)" : "";
  }
  if (logoutBtn) logoutBtn.style.display = isAdminUser ? "inline-flex" : "none";
}

function openAdminModal() {
  const inp = document.getElementById("adminTokenInput");
  if (inp) inp.value = "";
  updateAdminUI();
  document.getElementById("adminModal").style.display = "grid";
  if (inp) setTimeout(() => inp.focus(), 50);
}

function closeAdminModal() {
  document.getElementById("adminModal").style.display = "none";
}

async function submitAdminAuth() {
  const inp = document.getElementById("adminTokenInput");
  const tok = (inp?.value || "").trim();
  if (!tok) { showToast("请输入管理员口令"); return; }
  try {
    const r = await apiFetch("/api/admin/auth", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ token: tok }),
    });
    const data = await r.json().catch(() => ({}));
    if (!r.ok || !data.ok) {
      showToast(data.error || "管理员口令错误");
      return;
    }
    setAdminToken(tok);
    isAdminUser = true;
    updateAdminUI();
    closeAdminModal();
    showToast("管理员权限已解锁");
    loadRunHistory();
  } catch (e) {
    showToast("验证请求失败: " + e.message);
  }
}

function logoutAdmin() {
  setAdminToken("");
  isAdminUser = false;
  updateAdminUI();
  closeAdminModal();
  showToast("已退出管理员模式");
  loadRunHistory();
}

// Three.js scene & playback state
const threeCtx = {
  renderer: null,
  scene: null,
  camera: null,
  earthMesh: null,
  cloudMesh: null,
  orbitGroup: null,
  spacecraft: null,
  nadirLine: null,
  moonGroup: null,
  moonTex: null,
  // Spherical camera controls
  theta: 0.72,
  phi: 1.08,
  radius: 3.4,
  target: null,      // THREE.Vector3 initialized in initThreeScene
  dragging: false,
  dragMode: "rotate",// "rotate" | "pan"
  lastX: 0,
  lastY: 0,
  earthSpin: true,
  followSat: false,
  spacecraftThreeAxis: null,
  spacecraftSphere: null,
  // Playback state
  playing: true,
  playSpeed: 1.0,
  progress: 0.0,     // 0..1 along track
  lastFrameMs: 0,
  scenePoints: [],   // THREE.Vector3[] scaled in scene units
  moonPoints: [],    // THREE.Vector3[] scaled in scene units (DE442 Moon GCRS)
  moonMesh: null,
  earthSceneR: 1.0,
};

function currentWorkflow() {
  if (primaryMode === "forecast") return "forecast";
  if (regime === "cislunar") return "cislunar_od";
  return obsType;
}

function showToast(msg) {
  const el = document.getElementById("toast");
  el.textContent = msg;
  el.classList.add("show");
  clearTimeout(showToast._t);
  showToast._t = setTimeout(() => el.classList.remove("show"), 2800);
}

function fmtBytes(bytes) {
  if (bytes == null) return "-";
  if (bytes < 1024) return `${bytes} B`;
  if (bytes < 1024 * 1024) return `${(bytes / 1024).toFixed(1)} KB`;
  return `${(bytes / (1024 * 1024)).toFixed(2)} MB`;
}

function fmtSci(v, digits = 3) {
  if (v == null || Number.isNaN(v)) return "-";
  if (v === 0) return "0";
  const a = Math.abs(v);
  if (a >= 1e-2 && a < 1e4) return Number(v).toFixed(digits);
  return Number(v).toExponential(digits);
}

function escHtml(s) {
  return String(s ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

/* ==================== SEGMENTED CONTROLS & NAVIGATION ==================== */
document.getElementById("primaryModeSeg").addEventListener("click", (e) => {
  const btn = e.target.closest(".seg-btn");
  if (!btn) return;
  primaryMode = btn.dataset.primary;
  extraJobFields = {};
  document.getElementById("exampleSelect").value = "";
  if (primaryMode === "forecast") {
    initSource = "warm_json";
    const fcStartEl = document.getElementById("forecast_start_utc");
    const fcStartDateEl = document.getElementById("forecast_start_date");
    if (fcStartEl) fcStartEl.value = "";
    if (fcStartDateEl) fcStartDateEl.value = "";
    const warmSel = document.getElementById("warmHistorySelect");
    const warmInp = document.getElementById("warm_start_json");
    if (warmSel && warmInp && !warmInp.value.trim()) {
      const preferred = currentLoadedDir ? `${currentLoadedDir}/fit.solution.json` : "";
      const hasPref = preferred && Array.from(warmSel.options).some(o => o.value === preferred);
      if (hasPref) {
        warmSel.value = preferred;
        onSelectWarmHistory();
      } else if (warmSel.options.length > 1) {
        warmSel.selectedIndex = 1;
        onSelectWarmHistory();
      }
    }
  }
  syncSegmentedUI();
  updateFormVisibility();
});

document.getElementById("regimeSeg").addEventListener("click", (e) => {
  const btn = e.target.closest(".seg-btn");
  if (!btn) return;
  regime = btn.dataset.regime;
  extraJobFields = {};
  document.getElementById("exampleSelect").value = "";
  if (regime === "cislunar" && initSource === "auto_tle") initSource = "manual";
  syncSegmentedUI();
  updateFormVisibility();
});

document.getElementById("obsTypeSeg").addEventListener("click", (e) => {
  const btn = e.target.closest(".seg-btn");
  if (!btn) return;
  obsType = btn.dataset.obstype;
  extraJobFields = {};
  document.getElementById("exampleSelect").value = "";
  syncSegmentedUI();
  updateFormVisibility();
});

document.getElementById("initSourceSeg").addEventListener("click", (e) => {
  const btn = e.target.closest(".seg-btn");
  if (!btn) return;
  initSource = btn.dataset.initsrc;
  syncSegmentedUI();
  updateInitSourceUI();
});

document.getElementById("resultTabs").addEventListener("click", (e) => {
  const tab = e.target.closest(".viz-tab");
  if (!tab) return;
  document.querySelectorAll(".viz-tab").forEach(t => t.classList.remove("active"));
  tab.classList.add("active");
  document.querySelectorAll(".viz-pane").forEach(p => p.classList.remove("active"));
  document.getElementById(tab.dataset.pane).classList.add("active");
  if (tab.dataset.pane === "pane-orbit") resizeThreeRenderer();
  if (tab.dataset.pane === "pane-sigma") drawSigmaChart(lastSigmaPts);
  if (tab.dataset.pane === "pane-profile") drawProfileChart(lastTrackPts, lastTrackSummary);
});

document.getElementById("sigmaLegend").addEventListener("click", (e) => {
  const btn = e.target.closest(".legend-toggle");
  if (!btn || !btn.dataset.series) return;
  const k = btn.dataset.series;
  visibleSigma[k] = !visibleSigma[k];
  btn.classList.toggle("off", !visibleSigma[k]);
  drawSigmaChart(lastSigmaPts);
});

const logVerbSeg = document.getElementById("logVerbositySeg");
if (logVerbSeg) {
  logVerbSeg.addEventListener("click", (e) => {
    const btn = e.target.closest(".seg-btn");
    if (!btn || !btn.dataset.verbosity) return;
    logVerbosity = btn.dataset.verbosity;
    logVerbSeg.querySelectorAll(".seg-btn").forEach(b => b.classList.toggle("active", b.dataset.verbosity === logVerbosity));
    renderLogs(currentLogLines, true);
  });
}

function syncSegmentedUI() {
  document.querySelectorAll("#primaryModeSeg .seg-btn").forEach(b => {
    b.classList.toggle("active", b.dataset.primary === primaryMode);
  });
  document.querySelectorAll("#regimeSeg .seg-btn").forEach(b => {
    b.classList.toggle("active", b.dataset.regime === regime);
  });
  document.querySelectorAll("#obsTypeSeg .seg-btn").forEach(b => {
    b.classList.toggle("active", b.dataset.obstype === obsType);
  });
  document.querySelectorAll("#initSourceSeg .seg-btn").forEach(b => {
    b.classList.toggle("active", b.dataset.initsrc === initSource);
  });
}

function updateInitSourceUI() {
  document.getElementById("initAutoTlePane").style.display = initSource === "auto_tle" ? "block" : "none";
  document.getElementById("initManualPane").style.display = initSource === "manual" ? "block" : "none";
  document.getElementById("initWarmPane").style.display = initSource === "warm_json" ? "block" : "none";
}

function updateFormVisibility() {
  const wf = currentWorkflow();
  const isOd = primaryMode === "od";
  const isCis = regime === "cislunar";
  const isGnss = wf === "gnss_od";
  const isSlr = wf === "slr_crd";
  const isMix = wf === "mixed_near_earth";
  const isCisOd = wf === "cislunar_od";
  const isFc = wf === "forecast";

  document.getElementById("composerTitle").textContent = isOd ? "精密定轨配置" : "轨道预报配置";
  document.getElementById("obsTypeBox").style.display = (isOd && !isCis) ? "block" : "none";
  document.getElementById("satField").style.display = isCis ? "none" : "block";
  document.getElementById("obsField").style.display = isFc ? "none" : "block";
  document.getElementById("navField").style.display = isGnss ? "block" : "none";
  document.getElementById("attField").style.display = (isGnss || isMix) ? "block" : "none";
  document.getElementById("stationField").style.display = (isMix || isCisOd) ? "block" : "none";
  const fcRangeRow = document.getElementById("forecastRangeRow");
  if (fcRangeRow) fcRangeRow.style.display = "block";
  const fcStartLbl = document.getElementById("forecastStartLabel");
  if (fcStartLbl) fcStartLbl.textContent = isFc ? "预报起始时刻 (UTC，可选)" : "预报起点 (UTC，可选)";

  // Disable auto_tle option visually in Cislunar mode (no CelesTrak TLE for deep space)
  const autoBtn = document.querySelector('#initSourceSeg .seg-btn[data-initsrc="auto_tle"]');
  if (autoBtn) autoBtn.style.display = isCis ? "none" : "inline-flex";

  const obsLabel = document.getElementById("obsLabel");
  if (isGnss) obsLabel.textContent = "GNSS 观测文件 (RINEX 3)";
  else if (isSlr) obsLabel.textContent = "激光测距观测文件 (CRD .np2 / .crd)";
  else if (isCisOd) obsLabel.textContent = "地月观测文件 (CSV / TDM)";
  else obsLabel.textContent = "多源观测文件 (.xdd / .gae / .np2 / .csv，多文件逗号分隔)";

  document.getElementById("forecastDaysLabel").textContent = isFc
    ? "预报天数"
    : "定轨后连续预报天数 (0 为仅定轨)";

  updateInitSourceUI();
  renderSatSummary();
  syncForecastRangeFromObs(false);
}

/* ==================== INIT ==================== */
async function init() {
  try {
    initThreeScene();
  } catch (e) {
    console.error("Three.js init failed:", e);
    const hud = document.getElementById("orbitHudInfo");
    if (hud) hud.textContent = "当前浏览器环境不支持 WebGL 3D 渲染，图表与计算功能仍可正常使用。";
  }
  syncSegmentedUI();
  initObsAndForecastControls();
  updateFormVisibility();
  // Modal backdrop & Escape close
  for (const [id, fn] of [["browseModal", closeBrowse], ["dryRunModal", closeDryRun], ["adminModal", closeAdminModal], ["previewModal", closePreview]]) {
    const m = document.getElementById(id);
    if (m) m.addEventListener("click", (ev) => { if (ev.target === m) fn(); });
  }
  document.addEventListener("keydown", (ev) => {
    if (ev.key === "Escape") { closeBrowse(); closeDryRun(); closeAdminModal(); closePreview(); }
  });
  await Promise.all([loadSystemInfo(), loadSatellites(), loadRunHistory(), syncInitialStatus()]);
  const sharedRun = new URLSearchParams(window.location.search).get("run");
  if (sharedRun) {
    await loadResults(sharedRun, true);
    showToast(`已打开共享算例: ${sharedRun}`);
  }
  setInterval(loadSystemInfo, 30000);
}

async function loadSystemInfo() {
  try {
    const r = await apiFetch("/api/system");
    const s = await r.json();
    const backend = (s.atmosphere_backend || "unknown").toUpperCase();
    const disk = s.disk_free_gb != null ? `${s.disk_free_gb} GB 可用` : "";
    document.getElementById("sysSummary").textContent = `${s.hostname} / ${backend} / ${disk}`;
    isAdminUser = Boolean(s.is_admin);
    updateAdminUI();
  } catch {
    document.getElementById("sysSummary").textContent = "服务器连接异常";
  }
}

const GENERIC_PLATFORMS = {
  SPHERE: {
    label: "通用球形近似 (Cannonball 球体)",
    mass_kg: 500.0,
    srp_area_m2: 2.0,
    drag_area_m2: 2.0,
    gravity_degree: 60,
    include_drag: true,
    note: "球形/Cannonball：各向同性截面，适合未知姿态或球形目标",
  },
  BOX_WING_6PLUS2: {
    label: "通用 Box-Wing 近似 (6+2 帆板 + Sentman 阻力)",
    mass_kg: 1000.0,
    srp_area_m2: 10.5,
    drag_area_m2: 5.5,
    gravity_degree: 90,
    include_drag: true,
    note: "6+2 Box-Wing：主体 6 面 + 对日跟踪双太阳翼 + Sentman 自由分子流阻力",
  },
  BOX_WING_6FACE: {
    label: "通用 Box-Wing 近似 (6 面体局部轨道系)",
    mass_kg: 1500.0,
    srp_area_m2: 15.8,
    drag_area_m2: 3.21,
    gravity_degree: 90,
    include_drag: true,
    note: "6 面 Box-Wing：局部轨道系六面光学/阻力辐射模型",
  },
  CUSTOM: {
    label: "完全自定义参数 (CUSTOM)",
    mass_kg: 1000.0,
    srp_area_m2: 10.0,
    drag_area_m2: 5.0,
    gravity_degree: 60,
    include_drag: true,
    note: "完全自定义物理参数（默认无特定外形表，按标量面积计算）",
  },
};

async function loadSatellites() {
  try {
    const r = await apiFetch("/api/satellites");
    const data = await r.json();
    catalogData = data.satellites || {};
    cachedSatData = data.cached_satellites || {};
    rebuildSatelliteSelect();
    onSatelliteChange();
  } catch (e) {
    showToast("加载卫星目录失败: " + e.message);
  }
}

function rebuildSatelliteSelect(selectId = null) {
  const sel = document.getElementById("satellite_id");
  const prev = selectId || sel.value;
  sel.innerHTML = "";

  const grpPreset = document.createElement("optgroup");
  grpPreset.label = "预设卫星平台";
  for (const id of Object.keys(catalogData)) {
    const opt = document.createElement("option");
    opt.value = id;
    opt.textContent = id;
    grpPreset.appendChild(opt);
  }
  sel.appendChild(grpPreset);

  const cachedKeys = Object.keys(cachedSatData);
  if (cachedKeys.length) {
    const grpCached = document.createElement("optgroup");
    grpCached.label = "已保存的本地卫星";
    for (const id of cachedKeys) {
      const s = cachedSatData[id];
      const opt = document.createElement("option");
      opt.value = id;
      opt.textContent = s.norad_id ? `${id} (NORAD ${s.norad_id})` : id;
      grpCached.appendChild(opt);
    }
    sel.appendChild(grpCached);
  }

  const grpApprox = document.createElement("optgroup");
  grpApprox.label = "通用近似模型";
  for (const [id, meta] of Object.entries(GENERIC_PLATFORMS)) {
    const opt = document.createElement("option");
    opt.value = id;
    opt.textContent = meta.label;
    grpApprox.appendChild(opt);
  }
  sel.appendChild(grpApprox);

  if (prev && [...sel.options].some(o => o.value === prev)) sel.value = prev;
}

async function lookupSatellite() {
  const q = document.getElementById("sat_lookup_query").value.trim();
  if (!q) { showToast("请输入卫星名称或 NORAD 编号"); return; }
  const btn = document.getElementById("satLookupBtn");
  btn.disabled = true;
  btn.textContent = "查询中...";
  try {
    const r = await apiFetch("/api/satellite-lookup", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ query: q }),
    });
    const res = await r.json();
    if (!r.ok || !res.ok || !res.satellite) {
      showToast(res.error || "未找到该卫星");
      return;
    }
    const sat = res.satellite;
    if (sat.cache_source === "custom_cache.json" || sat.cache_source === "online -> saved to custom_cache.json") {
      cachedSatData[sat.id] = sat;
    }
    rebuildSatelliteSelect(sat.id);
    onSatelliteChange();
    const srcHint = sat.cached ? "命中本地缓存" : "已联网获取并保存本地";
    showToast(`${srcHint}: ${sat.id} (NORAD ${sat.norad_id || "-"})`);
    renderLogs([`[apsis_gui] ${srcHint}: ${sat.description || sat.id}`]);
  } catch (e) {
    showToast("查询失败: " + e.message);
  } finally {
    btn.disabled = false;
    btn.textContent = "查询并保存";
  }
}

function onSatelliteChange() {
  const id = document.getElementById("satellite_id").value;
  const sat = catalogData[id] || cachedSatData[id];
  if (sat && sat.norad_id) {
    document.getElementById("norad_id").value = String(sat.norad_id);
  }
  const gen = GENERIC_PLATFORMS[id];
  const cached = cachedSatData[id];
  if (gen) {
    document.getElementById("phys_mass_kg").value = gen.mass_kg;
    document.getElementById("phys_srp_area").value = gen.srp_area_m2;
    document.getElementById("phys_drag_area").value = gen.drag_area_m2;
    document.getElementById("phys_grav_deg").value = gen.gravity_degree;
    document.getElementById("phys_include_drag").value = gen.include_drag ? "true" : "false";
    document.getElementById("customPhysTitle").textContent = gen.note;
  } else if (cached) {
    document.getElementById("phys_mass_kg").value = cached.mass_kg ?? 500;
    document.getElementById("phys_srp_area").value = cached.srp_area_m2 ?? 2.0;
    document.getElementById("phys_drag_area").value = cached.drag_area_m2 ?? 2.0;
    document.getElementById("phys_grav_deg").value = cached.gravity_degree ?? 60;
    document.getElementById("phys_include_drag").value = cached.include_drag === false ? "false" : "true";
    document.getElementById("customPhysTitle").textContent = cached.description || id;
  }
  renderSatSummary();
}

function renderSatSummary() {
  const box = document.getElementById("satSummary");
  const customBox = document.getElementById("customPhysBox");
  if (regime === "cislunar") {
    box.style.display = "none";
    customBox.style.display = "none";
    return;
  }
  const id = document.getElementById("satellite_id").value;
  const sat = catalogData[id];
  const gen = GENERIC_PLATFORMS[id];
  const cached = cachedSatData[id];
  if (gen || cached) {
    box.style.display = "none";
    customBox.style.display = "block";
    return;
  }
  customBox.style.display = "none";
  if (!sat) { box.style.display = "none"; return; }
  const latest = (sat.periods && sat.periods.length) ? sat.periods[sat.periods.length - 1] : {};
  const mass = latest.mass_kg != null ? `${latest.mass_kg} kg` : "-";
  const dragArea = sat.drag_area_m2 != null ? `${sat.drag_area_m2} m²` : "-";
  const srpArea = sat.srp_area_m2 != null ? `${sat.srp_area_m2} m²` : "-";
  const deg = sat.gravity_degree != null ? `N=${sat.gravity_degree}` : "-";
  const norad = sat.norad_id ? `NORAD ${sat.norad_id}` : "";
  box.innerHTML = `
    ${norad ? `<span><strong>${norad}</strong></span>` : ""}
    <span>质量 <strong>${mass}</strong></span>
    <span>光压面积 <strong>${srpArea}</strong></span>
    <span>阻力面积 <strong>${dragArea}</strong></span>
    <span>重力阶数 <strong>${deg}</strong></span>
  `;
  box.style.display = "flex";
}

/* ==================== 6D STATE & TLE HELPERS ==================== */
function setManualStateInputs(vec, epochStr, syncTleEpoch = true) {
  const ids = ["st_x", "st_y", "st_z", "st_vx", "st_vy", "st_vz"];
  if (Array.isArray(vec) && vec.length === 6) {
    ids.forEach((id, i) => {
      document.getElementById(id).value = Number(vec[i]).toFixed(3);
    });
  } else {
    ids.forEach(id => { document.getElementById(id).value = ""; });
  }
  if (epochStr !== undefined) {
    document.getElementById("epoch_utc").value = epochStr || "";
    if (syncTleEpoch) {
      document.getElementById("tle_epoch_utc").value = epochStr || "";
    }
  }
}

function getManualStateVector() {
  const ids = ["st_x", "st_y", "st_z", "st_vx", "st_vy", "st_vz"];
  const vals = ids.map(id => document.getElementById(id).value.trim());
  if (vals.every(v => v === "")) return null;
  const nums = vals.map(v => parseFloat(v));
  if (nums.some(n => Number.isNaN(n))) return null;
  return nums;
}

function fillExampleState() {
  if (regime === "cislunar") {
    setManualStateInputs(
      [-392040947.515, 179375316.726, 85456324.512, -226.539, -633.486, -362.616],
      "2026-11-04T00:00:00.000"
    );
    showToast("已填入地月空间示例初值");
  } else if (document.getElementById("satellite_id").value === "LAGEOS-1") {
    setManualStateInputs(
      [1401548.383, 5212344.226, 11018305.121, 3436.526, -4254.667, 1602.252],
      "2026-01-03T23:58:00.000Z"
    );
    showToast("已填入 LAGEOS-1 示例初值");
  } else {
    setManualStateInputs(
      [4127057.038, 1166216.865, -5768689.778, -5057.669, -3358.225, -4300.310],
      "2026-05-19T23:59:42.000Z"
    );
    showToast("已填入 Sentinel-3A 示例初值");
  }
}

async function fetchAndFillTle() {
  const btn = document.getElementById("fetchTleBtn");
  const note = document.getElementById("tleStatusNote");
  btn.disabled = true;
  btn.textContent = "正在下载...";
  try {
    let epVal = document.getElementById("tle_epoch_utc").value.trim();
    if (!epVal) {
      const sDate = document.getElementById("obs_start_date")?.value;
      if (obsSpanData && obsSpanData.ok) {
        epVal = (sDate && sDate !== obsSpanData.first_date) ? `${sDate}T00:00:00.000Z` : (obsSpanData.first_utc || "");
      } else if (sDate && /^\d{4}-\d{2}-\d{2}$/.test(sDate)) {
        epVal = `${sDate}T00:00:00.000Z`;
      }
    }
    const r = await apiFetch("/api/tle-state", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        norad_id: document.getElementById("norad_id").value.trim(),
        satellite_id: document.getElementById("satellite_id").value,
        epoch_utc: epVal,
        nav_dir: document.getElementById("nav_dir")?.value.trim() || "",
      }),
    });
    const data = await r.json();
    if (!r.ok || !data.ok) {
      note.style.display = "block";
      note.innerHTML = `<span style="color:var(--err);">获取失败: ${escHtml(data.error || "未知错误")}</span>`;
      return;
    }
    // Always bind the returned epoch_utc with the state vector so state and epoch never mismatch
    setManualStateInputs(data.state, data.epoch_utc, true);
    const curKey = `${document.getElementById("norad_id").value.trim()}|${document.getElementById("satellite_id").value}|${data.epoch_utc}`;
    lastTlePreview = { key: curKey, state: data.state, epoch_utc: data.epoch_utc };
    const fbHtml = data.fallback_reason ? `<br /><span style="color:var(--muted);">已回退 TLE (${escHtml(data.fallback_reason)})</span>` : "";
    note.style.display = "block";
    note.innerHTML = `
      <strong>${escHtml(data.name)}</strong> (${escHtml(data.source)}, ${escHtml(data.propagator)})<br />
      星历历元: ${escHtml(data.tle_epoch_utc)} / 目标历元: ${escHtml(data.epoch_utc)}<br />
      已生成初值: [${data.state.map(v => Number(v).toFixed(1)).join(", ")}]${fbHtml}
    `;
    showToast(`已生成初始六维状态 (${data.propagator})`);
  } catch (e) {
    note.style.display = "block";
    note.innerHTML = `<span style="color:var(--err);">请求异常: ${escHtml(e.message)}</span>`;
  } finally {
    btn.disabled = false;
    btn.textContent = "立即下载并预览初值";
  }
}

async function parseManualTle() {
  const raw = document.getElementById("manual_tle_text").value.trim();
  const lines = raw.split(/\r?\n/).map(s => s.trim()).filter(Boolean);
  const l1 = lines.find(l => l.startsWith("1 "));
  const l2 = lines.find(l => l.startsWith("2 "));
  if (!l1 || !l2) {
    showToast("请粘贴包含 '1 ' 和 '2 ' 开头的完整两行 TLE");
    return;
  }
  try {
    const r = await apiFetch("/api/tle-state", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        tle_line1: l1,
        tle_line2: l2,
        epoch_utc: document.getElementById("epoch_utc").value.trim(),
      }),
    });
    const data = await r.json();
    if (!r.ok || !data.ok) { showToast(data.error || "TLE 解析失败"); return; }
    setManualStateInputs(data.state, data.epoch_utc);
    syncForecastRangeFromObs(false);
    showToast(`已解析 TLE (${data.propagator}) 并填入六维状态`);
  } catch (e) {
    showToast("TLE 解析请求异常: " + e.message);
  }
}

/* ==================== EXAMPLES & JOB SERIALIZATION ==================== */
function buildJobPayload() {
  const wf = currentWorkflow();
  const pe = document.getElementById("phys_est").value;
  const fcDaysRaw = parseFloat(document.getElementById("forecast_days").value || "0");
  const outStepRaw = parseFloat(document.getElementById("output_step_seconds").value || "120");
  const decRaw = parseFloat(document.getElementById("decimate_seconds").value || "120");
  const job = {
    ...extraJobFields,
    workflow: wf,
    regime: regime,
    init_source: initSource,
    satellite_id: document.getElementById("satellite_id").value,
    forecast_days: Number.isNaN(fcDaysRaw) ? 0 : (wf === "forecast" ? fcDaysRaw : Math.max(0, fcDaysRaw)),
    output_step_seconds: (Number.isNaN(outStepRaw) || outStepRaw === 0) ? 120 : (wf === "forecast" ? outStepRaw : Math.max(1, outStepRaw)),
    decimate_seconds: Number.isNaN(decRaw) ? 120 : Math.max(1, decRaw),
    apsis_exe: document.getElementById("apsis_exe").value.trim(),
    estimate_cd: pe !== "none",
    estimate_cr: pe === "cd_cr" || pe === "pw_rtn",
    estimate_rtn: pe === "pw_rtn",
  };

  // Generic / Custom physical parameters override
  delete job.mass_kg;
  delete job.srp_area_m2;
  delete job.drag_area_m2;
  delete job.gravity_degree;
  delete job.include_drag;
  if (regime !== "cislunar" && (GENERIC_PLATFORMS[job.satellite_id] || cachedSatData[job.satellite_id])) {
    const m = parseFloat(document.getElementById("phys_mass_kg").value);
    const sa = parseFloat(document.getElementById("phys_srp_area").value);
    const da = parseFloat(document.getElementById("phys_drag_area").value);
    const gd = parseInt(document.getElementById("phys_grav_deg").value, 10);
    if (!Number.isNaN(m)) job.mass_kg = m;
    if (!Number.isNaN(sa)) job.srp_area_m2 = sa;
    if (!Number.isNaN(da)) job.drag_area_m2 = da;
    if (!Number.isNaN(gd)) job.gravity_degree = gd;
    job.include_drag = document.getElementById("phys_include_drag").value === "true";
  }

  // Only include input paths relevant to the active workflow
  const allowedPathFields = new Set();
  if (wf !== "forecast") allowedPathFields.add("obs_file");
  if (wf === "gnss_od") allowedPathFields.add("nav_dir");
  if (wf === "gnss_od" || wf === "mixed_near_earth") allowedPathFields.add("attitude_file");
  if (wf === "mixed_near_earth" || wf === "cislunar_od") allowedPathFields.add("station_file");

  for (const f of ["obs_file", "nav_dir", "attitude_file", "station_file"]) {
    const el = document.getElementById(f);
    if (allowedPathFields.has(f) && el && el.value.trim()) job[f] = el.value.trim();
    else delete job[f];
  }

  delete job.obs_start_utc;
  delete job.obs_end_utc;
  if (wf !== "forecast" && obsSpanData && obsSpanData.ok) {
    const sDate = document.getElementById("obs_start_date").value;
    const eDate = document.getElementById("obs_end_date").value;
    if (sDate && sDate !== obsSpanData.first_date) job.obs_start_utc = sDate;
    if (eDate && eDate !== obsSpanData.last_date) job.obs_end_utc = eDate;
  }

  const fcStart = document.getElementById("forecast_start_utc")?.value.trim();
  if (fcStart) job.forecast_start_utc = fcStart;
  else delete job.forecast_start_utc;

  // Initial state handling by initSource
  delete job.warm_start_json;
  delete job.state;
  delete job.epoch_utc;
  delete job.norad_id;

  if (initSource === "warm_json") {
    const w = document.getElementById("warm_start_json").value.trim();
    if (w) job.warm_start_json = w;
  } else if (initSource === "manual") {
    const ep = document.getElementById("epoch_utc").value.trim();
    if (ep) job.epoch_utc = ep;
    const vec = getManualStateVector();
    if (vec) job.state = vec;
  } else {
    // auto_tle
    const norad = document.getElementById("norad_id").value.trim();
    if (norad) job.norad_id = parseInt(norad, 10);
    const ep = document.getElementById("tle_epoch_utc").value.trim();
    if (ep) job.epoch_utc = ep;
    // Reuse previewed state only if norad/satellite/epoch are non-empty and match the previewed state exactly
    const curKey = `${norad}|${job.satellite_id}|${ep}`;
    if (ep && lastTlePreview && lastTlePreview.key === curKey && Array.isArray(lastTlePreview.state) && wf !== "gnss_od") {
      job.state = lastTlePreview.state;
    }
  }
  return job;
}

async function applyJobToForm(job, fileLabel = "") {
  const wf = job.workflow || "gnss_od";
  if (wf === "forecast") {
    primaryMode = "forecast";
    regime = job.regime === "cislunar" ? "cislunar" : "near-earth";
  } else if (wf === "cislunar_od") {
    primaryMode = "od";
    regime = "cislunar";
  } else {
    primaryMode = "od";
    regime = "near-earth";
    obsType = ["gnss_od", "slr_crd", "mixed_near_earth"].includes(wf) ? wf : "gnss_od";
  }

  const handled = new Set([
    "workflow", "satellite_id", "forecast_days", "output_step_seconds",
    "decimate_seconds", "apsis_exe", "estimate_cd", "estimate_cr", "estimate_rtn",
    "obs_file", "nav_dir", "attitude_file", "station_file", "warm_start_json",
    "epoch_utc", "regime", "state", "init_source", "norad_id",
    "forecast_start_utc", "obs_start_utc", "obs_end_utc",
    "mass_kg", "srp_area_m2", "drag_area_m2", "gravity_degree", "include_drag",
  ]);
  extraJobFields = {};
  for (const [k, v] of Object.entries(job)) {
    if (!handled.has(k)) extraJobFields[k] = v;
  }

  if (job.satellite_id) {
    const satSel = document.getElementById("satellite_id");
    if ([...satSel.options].some(o => o.value === job.satellite_id)) {
      satSel.value = job.satellite_id;
    } else {
      showToast(`警告: 卫星 "${job.satellite_id}" 不在当前列表，已保留当前选择`);
    }
    onSatelliteChange();
  }
  // Restore explicit physical overrides if provided in JSON
  if (job.mass_kg != null) document.getElementById("phys_mass_kg").value = job.mass_kg;
  if (job.srp_area_m2 != null) document.getElementById("phys_srp_area").value = job.srp_area_m2;
  if (job.drag_area_m2 != null) document.getElementById("phys_drag_area").value = job.drag_area_m2;
  if (job.gravity_degree != null) document.getElementById("phys_grav_deg").value = job.gravity_degree;
  if (job.include_drag != null) document.getElementById("phys_include_drag").value = job.include_drag ? "true" : "false";

  document.getElementById("output_dir").value =
    `experiments/gui_${wf}` + (wf === "forecast" ? `_${regime}` : "");

  for (const f of ["obs_file", "nav_dir", "attitude_file", "station_file", "warm_start_json"]) {
    const el = document.getElementById(f);
    if (el) el.value = job[f] || "";
  }
  document.getElementById("forecast_start_utc").value = job.forecast_start_utc || "";
  const fcStartDateEl = document.getElementById("forecast_start_date");
  if (fcStartDateEl) {
    const mFs = String(job.forecast_start_utc || "").match(/^(\d{4}-\d{2}-\d{2})/);
    fcStartDateEl.value = mFs ? mFs[1] : "";
  }
  lastTlePreview = null;

  if (job.warm_start_json) {
    initSource = "warm_json";
  } else if (Array.isArray(job.state) && job.state.length === 6) {
    initSource = "manual";
    setManualStateInputs(job.state, job.epoch_utc || "");
  } else {
    initSource = regime === "cislunar" ? "manual" : "auto_tle";
    setManualStateInputs(null, job.epoch_utc || "");
  }
  if (job.norad_id != null) document.getElementById("norad_id").value = String(job.norad_id);

  document.getElementById("forecast_days").value = job.forecast_days ?? 0;
  document.getElementById("output_step_seconds").value = job.output_step_seconds ?? 120;
  document.getElementById("decimate_seconds").value = job.decimate_seconds ?? 120;
  if (job.apsis_exe) document.getElementById("apsis_exe").value = job.apsis_exe;

  if (job.estimate_rtn) document.getElementById("phys_est").value = "pw_rtn";
  else if (job.estimate_cd === false && job.estimate_cr === false) document.getElementById("phys_est").value = "none";
  else if (job.estimate_cd && job.estimate_cr) document.getElementById("phys_est").value = "cd_cr";
  else if (job.estimate_cd) document.getElementById("phys_est").value = "cd_only";
  else document.getElementById("phys_est").value = "cd_cr";

  document.getElementById("tleStatusNote").style.display = "none";
  syncSegmentedUI();
  updateFormVisibility();
  renderObsMultiBox();
  if (wf !== "forecast" && job.obs_file) {
    await scanObsSpan(true, false);
    if (obsSpanData && obsSpanData.ok) {
      const sEl = document.getElementById("obs_start_date");
      const eEl = document.getElementById("obs_end_date");
      if (job.obs_start_utc && /^\d{4}-\d{2}-\d{2}/.test(job.obs_start_utc)) {
        sEl.value = job.obs_start_utc.slice(0, 10);
      }
      if (job.obs_end_utc && /^\d{4}-\d{2}-\d{2}/.test(job.obs_end_utc)) {
        eEl.value = job.obs_end_utc.slice(0, 10);
      }
      renderObsCalendar();
    }
  } else {
    obsSpanData = null;
    const panel = document.getElementById("obsSpanPanel");
    if (panel) panel.style.display = "none";
    document.getElementById("obs_start_date").value = "";
    document.getElementById("obs_end_date").value = "";
  }
  syncForecastRangeFromObs(false);
  if (fileLabel) {
    renderLogs([`[apsis_gui] 已加载示例配置: ${fileLabel}`]);
    showToast(`已加载示例: ${fileLabel}`);
  }
}

async function loadSelectedExample() {
  const val = document.getElementById("exampleSelect").value;
  if (!val) return;
  const [mode, reg] = val.split("|");
  try {
    const r = await apiFetch(`/api/example?mode=${encodeURIComponent(mode)}&regime=${encodeURIComponent(reg)}`);
    const data = await r.json();
    if (!r.ok || !data.job) { showToast(data.error || "加载示例失败"); return; }
    await applyJobToForm(data.job, data.file);
  } catch (e) {
    showToast("加载示例失败: " + e.message);
  }
}

function downloadJob() {
  const wf = currentWorkflow();
  const blob = new Blob([JSON.stringify(buildJobPayload(), null, 2)], { type: "application/json" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = `apsis_${wf}.json`;
  a.click();
  showToast("已导出 JSON 配置");
}

function triggerImportJob() { document.getElementById("importJobInput").click(); }

function handleImportJob(ev) {
  const file = ev.target.files[0];
  if (!file) return;
  const reader = new FileReader();
  reader.onload = () => {
    try { applyJobToForm(JSON.parse(reader.result), file.name); }
    catch (e) { showToast("JSON 解析失败: " + e.message); }
  };
  reader.readAsText(file);
  ev.target.value = "";
}

/* ==================== VALIDATION & DRY-RUN ==================== */
function validateJobForm(job) {
  const wf = job.workflow;
  if (["gnss_od", "slr_crd", "mixed_near_earth", "cislunar_od"].includes(wf) && !job.obs_file) {
    document.getElementById("obs_file").focus();
    return "缺少观测文件 (obs_file)，请填写路径、浏览/上传文件，或从顶部下拉框选择内置示例。";
  }
  if (wf === "gnss_od" && !job.nav_dir && !job.gnss_sp3_file) {
    document.getElementById("nav_dir").focus();
    return "GNSS 定轨需要填写导航产品目录 (nav_dir)。";
  }
  if (initSource === "manual" && wf !== "gnss_od") {
    if (!job.epoch_utc) {
      document.getElementById("epoch_utc").focus();
      return "手动模式下请填写初值历元 (UTC)，或点击「填入示例初值」。";
    }
    if (!Array.isArray(job.state) || job.state.length !== 6) {
      document.getElementById("st_x").focus();
      return "手动模式下请完整填写 X/Y/Z 与 Vx/Vy/Vz 共 6 个数值。";
    }
  }
  if (initSource === "warm_json" && !job.warm_start_json) {
    document.getElementById("warm_start_json").focus();
    return "请选择或上传热启动解文件 (fit.solution.json)。";
  }
  return null;
}

async function previewDryRun() {
  const job = buildJobPayload();
  const vErr = validateJobForm(job);
  if (vErr) { renderLogs([`[apsis_gui] 校验提示: ${vErr}`]); showToast(vErr); return; }
  try {
    const r = await apiFetch("/api/dry-run", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ job }),
    });
    const data = await r.json();
    if (!r.ok || !data.ok) {
      const msg = data.error || "未知错误";
      renderLogs([`[apsis_gui] 配置预演失败: ${msg}`]);
      showToast(msg);
      return;
    }
    document.getElementById("dryRunCmd").textContent = data.command || "";
    document.getElementById("dryRunNmlTitle").textContent = `生成的配置文件 (${data.nml_name || "无"})`;
    document.getElementById("dryRunNml").textContent = data.nml_text || "(此工况不生成 .nml 文件)";
    document.getElementById("dryRunModal").style.display = "grid";
  } catch (e) {
    showToast("配置预演请求失败: " + e.message);
  }
}
function closeDryRun() { document.getElementById("dryRunModal").style.display = "none"; }

/* ==================== RUN / STOP / STATUS ==================== */
function setRunStatus(state, text) {
  const el = document.getElementById("runStatus");
  el.classList.remove("running", "error");
  if (state === "running") el.classList.add("running");
  else if (state === "error") el.classList.add("error");
  el.textContent = text;
}

async function syncInitialStatus() {
  try {
    const r = await apiFetch("/api/status");
    const st = await r.json();
    if (st.running) {
      document.getElementById("runBtn").disabled = true;
      document.getElementById("stopBtn").disabled = false;
      document.getElementById("consoleTitle").textContent = `实时求解日志 (${st.out_dir || ""})`;
      setRunStatus("running", `运行中 ${(st.elapsed_s ?? 0).toFixed(1)}s`);
      renderLogs(st.logs || []);
      if (pollTimer) clearInterval(pollTimer);
      pollTimer = setInterval(pollStatus, 700);
    } else if (st.out_dir) {
      renderLogs(st.logs || []);
      loadResults(st.out_dir, false);
    }
  } catch {}
}

async function startRun() {
  if (runStarting) return;
  const job = buildJobPayload();
  const vErr = validateJobForm(job);
  if (vErr) { renderLogs([`[apsis_gui] 无法启动: ${vErr}`]); showToast(vErr); return; }
  const outDir = document.getElementById("output_dir").value.trim() || "experiments/gui_run_001";
  runStarting = true;
  document.getElementById("runBtn").disabled = true;
  try {
    const r = await apiFetch("/api/run", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ output_dir: outDir, job }),
    });
    const res = await r.json();
    if (!r.ok) {
      const msg = res.error || "启动失败";
      renderLogs([`[apsis_gui] 无法启动: ${msg}`]);
      showToast(msg);
      document.getElementById("runBtn").disabled = false;
      return;
    }

    document.getElementById("stopBtn").disabled = false;
    currentLoadedDir = res.out_dir || outDir;
    document.getElementById("consoleTitle").textContent = `实时求解日志 (${currentLoadedDir})`;
    const mConv = document.getElementById("mConv");
    mConv.className = "kpi-val running";
    mConv.textContent = "计算中";
    document.getElementById("mWrms").textContent = "-";
    document.getElementById("mCd").textContent = "-";
    document.getElementById("mCr").textContent = "-";
    document.getElementById("mElapsed").textContent = "0.0s";
    setRunStatus("running", "运行中 0.0s");
    renderLogs(["[apsis_gui] 任务已提交，正在等待求解器输出..."]);
    if (pollTimer) clearInterval(pollTimer);
    pollTimer = setInterval(pollStatus, 700);
  } catch (e) {
    renderLogs([`[apsis_gui] 启动请求异常: ${e.message}`]);
    showToast("启动请求异常: " + e.message);
    document.getElementById("runBtn").disabled = false;
  } finally {
    runStarting = false;
  }
}

async function stopRun() {
  try {
    const r = await apiFetch("/api/stop", { method: "POST" });
    if (!r.ok) { showToast("发送停止信号失败"); return; }
    showToast("已发送停止信号");
  } catch (e) {
    showToast("停止请求失败: " + e.message);
  }
}

async function pollStatus() {
  if (pollInFlight) return;
  pollInFlight = true;
  try {
    const r = await apiFetch("/api/status");
    if (!r.ok) return;
    const st = await r.json();
    renderLogs(st.logs || []);
    if (st.elapsed_s != null) document.getElementById("mElapsed").textContent = `${st.elapsed_s.toFixed(1)}s`;
    if (st.running) {
      setRunStatus("running", `运行中 ${(st.elapsed_s ?? 0).toFixed(1)}s`);
      return;
    }
    clearInterval(pollTimer);
    pollTimer = null;
    document.getElementById("runBtn").disabled = false;
    document.getElementById("stopBtn").disabled = true;
    if (st.exit_code === 0) {
      setRunStatus("ok", `已完成 (${(st.elapsed_s ?? 0).toFixed(1)}s)`);
      showToast("计算完成，已更新 3D 轨道演示与分析结果");
    } else if (st.exit_code != null) {
      setRunStatus("error", `退出码 ${st.exit_code}`);
      showToast(`任务结束，退出码 ${st.exit_code}`);
    } else {
      setRunStatus("ok", "就绪");
    }
    if (st.out_dir) loadResults(st.out_dir, false);
    loadRunHistory();
  } catch (_) {
    // Keep polling silently on transient network hiccup
  } finally {
    pollInFlight = false;
  }
}

/* ==================== LOGS ==================== */
function formatLogLineHtml(line) {
  const safe = escHtml(line);
  if (/error|failed|exception|traceback/i.test(line)) return `<div class="log-err">${safe}</div>`;
  if (/succeeded|complete|done|pass/i.test(line)) return `<div class="log-ok">${safe}</div>`;
  if (line.startsWith("[detail]")) return `<div style="color:var(--muted);">${safe}</div>`;
  if (line.startsWith("[apsis_gui]")) return `<div class="log-sys">${safe}</div>`;
  return `<div>${safe}</div>`;
}

function isLogLineBrief(line) {
  if (!line) return false;
  if (line.startsWith("[detail]")) return false;
  if (/^\[apsis_gui\]/i.test(line)) return true;
  if (/^\s*(Iter|Cislunar OD iter)\s+\d+/i.test(line)) return true;
  if (/OD stage timing:|Apsis .* done|Apsis .* complete|succeeded:|failed:|ERROR|FATAL|外部参考|forecast_eval/i.test(line)) return true;
  if (/IEEE_UNDERFLOW_FLAG|Backtrace|^#\d+\s+0x/i.test(line)) return false;
  return false;
}

function renderLogs(lines, forceRebuild = false) {
  const box = document.getElementById("logBox");
  const next = Array.isArray(lines) ? lines : [];
  if (!next.length) {
    currentLogLines = [];
    box.textContent = "就绪。";
    return;
  }
  const nearBottom = (box.scrollHeight - box.scrollTop - box.clientHeight) < 42;
  // Skip redundant DOM rewrite if identical and not forced
  if (
    !forceRebuild &&
    next.length === currentLogLines.length &&
    next[next.length - 1] === currentLogLines[currentLogLines.length - 1] &&
    next[0] === currentLogLines[0]
  ) {
    return;
  }
  const displayNext = logVerbosity === "brief" ? next.filter(isLogLineBrief) : next;
  // Incremental append when verbose and prefix matches
  if (
    !forceRebuild &&
    logVerbosity === "verbose" &&
    currentLogLines.length > 0 &&
    next.length > currentLogLines.length &&
    next[0] === currentLogLines[0] &&
    next[currentLogLines.length - 1] === currentLogLines[currentLogLines.length - 1]
  ) {
    const added = next.slice(currentLogLines.length);
    const frag = document.createElement("template");
    frag.innerHTML = added.map(formatLogLineHtml).join("");
    box.appendChild(frag.content);
  } else {
    box.innerHTML = displayNext.length
      ? displayNext.map(formatLogLineHtml).join("")
      : `<div class="log-sys">[简略模式] 暂无关键摘要行，可切换至“详细”查看完整输出。</div>`;
  }
  currentLogLines = next.slice();
  if (nearBottom || forceRebuild) box.scrollTop = box.scrollHeight;
}

async function copyLogs() {
  const text = currentLogLines.length ? currentLogLines.join("\n") : (document.getElementById("logBox").innerText || "").trim();
  if (!text || text === "就绪。") {
    showToast("暂无日志可复制");
    return;
  }
  if (navigator.clipboard && window.isSecureContext) {
    try {
      await navigator.clipboard.writeText(text);
      showToast("日志已复制");
      return;
    } catch (_) {}
  }
  const ta = document.createElement("textarea");
  ta.value = text;
  ta.setAttribute("readonly", "");
  ta.style.position = "fixed";
  ta.style.left = "-9999px";
  document.body.appendChild(ta);
  ta.select();
  ta.setSelectionRange(0, text.length);
  let ok = false;
  try {
    ok = document.execCommand("copy");
  } catch (_) {
    ok = false;
  }
  document.body.removeChild(ta);
  showToast(ok ? "日志已复制" : "复制失败，请手动选择复制");
}
function clearLogs() {
  currentLogLines = [];
  document.getElementById("logBox").textContent = "";
}

/* ==================== RESULTS & HISTORY ==================== */
let currentTargetName = "";
function clearResultsView() {
  currentLoadedDir = "";
  currentTargetName = "";
  const mTarget = document.getElementById("mTarget");
  if (mTarget) { mTarget.textContent = "-"; mTarget.title = ""; }
  document.getElementById("consoleTitle").textContent = "实时求解日志";
  const mConv = document.getElementById("mConv");
  mConv.className = "kpi-val";
  mConv.textContent = "-";
  document.getElementById("mWrms").textContent = "-";
  document.getElementById("mCd").textContent = "-";
  document.getElementById("mCr").textContent = "-";
  document.getElementById("mElapsed").textContent = "-";
  lastTrackPts = [];
  lastMoonPts = [];
  lastTrackSummary = {};
  lastSigmaPts = [];
  const chartTitle = document.getElementById("sigmaChartTitle");
  if (chartTitle) chartTitle.textContent = "预报不确定度 (m vs 预报天数)";
  const srcNote = document.getElementById("sigmaSourceNote");
  if (srcNote) {
    srcNote.textContent = "无外部事后精密星历时，此处显示协方差外推的形式误差 (1σ formal uncertainty)。";
    srcNote.style.color = "var(--muted)";
  }
  updateOrbitHud();
  updateThreeOrbit([], {});
  drawProfileChart([], {});
  drawSigmaChart([]);
  renderSolutionTable(null, null);
  renderFilesTable([]);
}

let currentLoadedJobConfig = null;
async function loadResults(outDir, loadHistLogs = true) {
  try {
    const r = await apiFetch("/api/results?dir=" + encodeURIComponent(outDir));
    if (!r.ok) { showToast(`加载结果失败 (${r.status})`); return; }
    const res = await r.json();
    currentLoadedDir = res.out_dir || outDir || "";
    currentLoadedJobConfig = res.job_config || null;
    currentTargetName = res.target_name || (currentLoadedJobConfig && (currentLoadedJobConfig.satellite || currentLoadedJobConfig.target)) || "";
    const mTarget = document.getElementById("mTarget");
    if (mTarget) {
      mTarget.textContent = currentTargetName || "-";
      mTarget.title = currentTargetName || "";
    }
    const shareBtn = document.getElementById("shareRunBtn");
    const applyBtn = document.getElementById("applyConfigBtn");
    if (shareBtn) shareBtn.disabled = !currentLoadedDir;
    if (applyBtn) applyBtn.disabled = !currentLoadedJobConfig;
    if (currentLoadedDir) {
      try {
        const u = new URL(window.location.href);
        u.searchParams.set("run", currentLoadedDir);
        window.history.replaceState({}, "", u.toString());
      } catch {}
    }
    document.getElementById("consoleTitle").textContent = `实时求解日志 (${currentTargetName ? currentTargetName + " · " : ""}${currentLoadedDir})`;

  const mConv = document.getElementById("mConv");
  const mWrms = document.getElementById("mWrms");
  const mCd = document.getElementById("mCd");
  const mCr = document.getElementById("mCr");
  const mElap = document.getElementById("mElapsed");
  mConv.className = "kpi-val";

  const s = res.solution;
  if (s) {
    if (s.converged === true) {
      mConv.textContent = s.iterations ? `收敛 (${s.iterations}次)` : "收敛";
      mConv.classList.add("ok");
    } else if (s.converged === false) {
      mConv.textContent = "未收敛";
      mConv.classList.add("err");
    } else if (s.engine) {
      mConv.textContent = "地月收敛";
      mConv.classList.add("ok");
    } else {
      mConv.textContent = "-";
    }
    mWrms.textContent = s.wrms != null ? fmtSci(s.wrms, 3) : (s.rms_range_m != null ? `${fmtSci(s.rms_range_m, 2)} m` : "-");
    mCd.textContent = (s.cd_values && s.cd_values.length) ? Number(s.cd_values[0]).toFixed(3) : "-";
    mCr.textContent = s.cr_scale != null ? Number(s.cr_scale).toFixed(3) : "-";
  } else {
    mConv.textContent = (res.orbit_track && res.orbit_track.length) ? "预报完成" : "-";
    if (res.orbit_track && res.orbit_track.length) mConv.classList.add("ok");
    mWrms.textContent = "-";
    mCd.textContent = "-";
    mCr.textContent = "-";
  }

  if (res.receipt) {
    const dur = res.receipt.elapsed_seconds ?? res.receipt.duration_s;
    if (dur != null) mElap.textContent = `${Number(dur).toFixed(2)}s`;
  }

  if (loadHistLogs && res.logs && res.logs.length) renderLogs(res.logs);

  lastTrackPts = res.orbit_track || [];
  lastMoonPts = res.moon_track || [];
  lastTrackSummary = res.orbit_summary || {};
  updateOrbitHud();
  updateThreeOrbit(lastTrackPts, lastTrackSummary, lastMoonPts);
  drawProfileChart(lastTrackPts, lastTrackSummary);

    const srcNote = document.getElementById("sigmaSourceNote");
    const chartTitle = document.getElementById("sigmaChartTitle");
    const ext = res.external_eval;
    if (res.forecast_error_source === "external_reference" && ext && Array.isArray(ext.series) && ext.series.length) {
      lastSigmaPts = ext.series;
      if (chartTitle) chartTitle.textContent = "预报精度对比 — 外部事后精密星历 O-C (m)";
      if (srcNote) {
        srcNote.textContent = `${res.forecast_error_note} ｜ 3D RMS ${fmtSci(ext.rms_3d_m, 3)} m (R ${fmtSci(ext.rms_r_m, 3)} / T ${fmtSci(ext.rms_t_m, 3)} / N ${fmtSci(ext.rms_n_m, 3)} m, max ${fmtSci(ext.max_3d_m, 3)} m, ${ext.n_matched}点)`;
        srcNote.style.color = "var(--ok)";
      }
    } else {
      lastSigmaPts = res.forecast_sigma || [];
      if (chartTitle) chartTitle.textContent = "预报不确定度 — 协方差外推形式误差 (1σ, m)";
      if (srcNote) {
        srcNote.textContent = res.forecast_error_note || "无外部事后精密星历，当前显示为协方差外推的形式误差 (1σ formal uncertainty)";
        srcNote.style.color = "var(--muted)";
      }
    }
    drawSigmaChart(lastSigmaPts);

    renderSolutionTable(s, res.receipt);
    renderFilesTable(res.files || []);
  } catch (e) {
    showToast("加载结果异常: " + e.message);
  }
}

function renderSolutionTable(s, receipt) {
  const wrap = document.getElementById("solutionTableWrap");
  if (!s && !receipt) {
    wrap.innerHTML = `<div style="padding:18px;color:var(--muted);font-size:var(--fs-sm);">暂无精密定轨解。</div>`;
    return;
  }
  let rows = "";
  if (currentTargetName || currentLoadedDir) {
    rows += `<tr>
      <td>目标名称</td>
      <td style="font-weight:600;">${escHtml(currentTargetName || "-")}</td>
      <td style="color:var(--muted);">目录: ${escHtml(currentLoadedDir || "-")}</td>
    </tr>`;
  }
  if (s) {
    if (s.epoch_utc) {
      const frameLbl = s.state_frame || (String(s.engine || "").includes("cislunar") ? "EARTH_RELATIVE_BCRS" : "GCRS");
      rows += `<tr>
        <td>状态历元 (UTC)</td>
        <td style="font-family:var(--mono);font-weight:600;">${escHtml(s.epoch_utc)}</td>
        <td style="color:var(--muted);">参考系: ${escHtml(frameLbl)}</td>
      </tr>`;
    }
    const labels = ["X (m)", "Y (m)", "Z (m)", "Vx (m/s)", "Vy (m/s)", "Vz (m/s)"];
    const vec = Array.isArray(s.state) ? s.state : (Array.isArray(s.parameters) ? s.parameters : []);
    const sig = Array.isArray(s.formal_sigma) ? s.formal_sigma : [];
    const names = Array.isArray(s.parameter_ids) ? s.parameter_ids : labels;
    for (let i = 0; i < Math.min(vec.length, 10); i++) {
      rows += `<tr>
        <td>${escHtml(names[i] || `Param ${i}`)}</td>
        <td>${Number(vec[i]).toPrecision(12)}</td>
        <td style="color:var(--muted);">${sig[i] != null ? "± " + fmtSci(sig[i], 3) : "-"}</td>
      </tr>`;
    }
    if (s.n_obs != null || s.observations != null) {
      rows += `<tr><td>观测数 / 降权数</td><td>${s.n_obs ?? s.observations}</td><td>降权 ${s.n_downweighted ?? 0}</td></tr>`;
    }
    if (s.sigma_3d_pos_m != null) {
      rows += `<tr><td>形式 3D 位置 / 速度标准差</td><td>${fmtSci(s.sigma_3d_pos_m, 3)} m</td><td>${fmtSci(s.sigma_3d_vel_m_s, 3)} m/s</td></tr>`;
    }
    if (s.bias_count) {
      rows += `<tr><td>模糊度 / 偏差参数数</td><td>${s.bias_count} 项</td><td>已收敛</td></tr>`;
    }
  }
  if (receipt) {
    const dur = receipt.elapsed_seconds ?? receipt.duration_s;
    rows += `<tr><td>Receipt 耗时 / 退出码</td><td>${dur != null ? Number(dur).toFixed(3) + " s" : "-"}</td><td>exit=${receipt.exit_code ?? receipt.returncode ?? "-"}</td></tr>`;
  }
  let covHtml = "";
  if (s && Array.isArray(s.covariance) && s.covariance.length > 0) {
    const cNames = Array.isArray(s.covariance_params) && s.covariance_params.length === s.covariance.length
      ? s.covariance_params
      : s.covariance.map((_, idx) => `P${idx + 1}`);
    const theadCols = cNames.map(n => `<th>${escHtml(n)}</th>`).join("");
    const bodyRows = s.covariance.map((row, ri) => {
      const cells = row.map((val, ci) => {
        const style = ri === ci ? "font-weight:600;color:var(--ink);" : "color:var(--muted);";
        return `<td style="font-family:var(--mono);font-size:11.5px;${style}">${fmtSci(val, 2)}</td>`;
      }).join("");
      return `<tr><td style="font-weight:600;white-space:nowrap;">${escHtml(cNames[ri])}</td>${cells}</tr>`;
    }).join("");
    covHtml = `
      <div style="margin-top:14px;padding:0 2px;">
        <div style="font-size:var(--fs-sm);font-weight:700;color:var(--ink);margin-bottom:6px;">
          动力学参数协方差矩阵 (${s.covariance.length}×${s.covariance.length})
        </div>
        <div style="overflow-x:auto;border:1px solid var(--border);border-radius:8px;">
          <table class="data-table">
            <thead><tr><th>参数</th>${theadCols}</tr></thead>
            <tbody>${bodyRows}</tbody>
          </table>
        </div>
      </div>
    `;
  }
  wrap.innerHTML = `
    <table class="data-table">
      <thead><tr><th>参数项</th><th>估计值</th><th>形式标准差 / 说明</th></tr></thead>
      <tbody>${rows}</tbody>
    </table>
    ${covHtml}
  `;
}

function renderFilesTable(files) {
  const tbody = document.getElementById("filesTbody");
  const zipBtn = document.getElementById("downloadZipBtn");
  document.getElementById("filesCount").textContent = files.length ? `(${files.length})` : "";
  if (zipBtn) zipBtn.disabled = !(files.length && currentLoadedDir);
  if (!files.length) {
    tbody.innerHTML = `<tr><td colspan="3" style="color:var(--muted);">暂无产物文件</td></tr>`;
    return;
  }
  tbody.innerHTML = files.map(f => `
    <tr>
      <td><button type="button" class="btn-link" data-action="preview" data-path="${escHtml(f.path)}" style="padding:0;text-align:left;">${escHtml(f.name)}</button></td>
      <td style="color:var(--muted);">${fmtBytes(f.size)}</td>
      <td style="text-align:right;white-space:nowrap;">
        <button type="button" class="btn-link" data-action="preview" data-path="${escHtml(f.path)}">预览</button>
        <a href="/api/download?path=${encodeURIComponent(f.path)}" download class="btn-link">下载</a>
      </td>
    </tr>
  `).join("");
}

document.getElementById("filesTbody").addEventListener("click", (ev) => {
  const btn = ev.target.closest("button[data-action='preview']");
  if (!btn || !btn.dataset.path) return;
  openArtifactPreview(btn.dataset.path);
});

async function openArtifactPreview(relPath) {
  try {
    const r = await apiFetch("/api/preview?path=" + encodeURIComponent(relPath));
    const data = await r.json();
    if (!r.ok || !data.ok) {
      showToast(data.error || "预览失败");
      return;
    }
    document.getElementById("previewTitle").textContent = `产物预览 — ${data.name}`;
    document.getElementById("previewMeta").textContent = `${data.path} ｜ ${fmtBytes(data.size)}${data.truncated ? " (仅显示前 256 KB，完整内容请下载查看)" : ""}`;
    document.getElementById("previewBody").textContent = data.text || "(空文件)";
    document.getElementById("previewDownloadLink").href = "/api/download?path=" + encodeURIComponent(data.path);
    document.getElementById("previewModal").style.display = "grid";
  } catch (e) {
    showToast("预览请求失败: " + e.message);
  }
}

let lastWarmEpochUtc = "";
async function onSelectWarmHistory() {
  const sel = document.getElementById("warmHistorySelect");
  const inp = document.getElementById("warm_start_json");
  const box = document.getElementById("warmSummaryBox");
  if (!sel || !inp || !sel.value) {
    lastWarmEpochUtc = "";
    if (box) box.style.display = "none";
    syncForecastRangeFromObs(false);
    return;
  }
  inp.value = sel.value;
  const fcStartEl = document.getElementById("forecast_start_utc");
  const fcStartDateEl = document.getElementById("forecast_start_date");
  if (fcStartEl) fcStartEl.value = "";
  if (fcStartDateEl) fcStartDateEl.value = "";
  const runDir = sel.value.replace(/\/fit\.solution\.json$/, "");
  try {
    const r = await apiFetch(`/api/results?dir=${encodeURIComponent(runDir)}`);
    const data = await r.json();
    const s = data.solution;
    if (s) {
      lastWarmEpochUtc = s.epoch_utc || "";
      const isCis = String(s.engine || "").toLowerCase().includes("cislunar");
      if ((isCis && regime !== "cislunar") || (!isCis && regime !== "near-earth")) {
        regime = isCis ? "cislunar" : "near-earth";
        syncSegmentedUI();
        updateFormVisibility();
      }
      const frameLbl = s.state_frame || (isCis ? "EARTH_RELATIVE_BCRS" : "GCRS");
      const vec = Array.isArray(s.state) ? s.state : (Array.isArray(s.parameters) ? s.parameters : []);
      const extras = [];
      if (s.cr_scale != null) extras.push(`Cr倍率=${Number(s.cr_scale).toFixed(4)}`);
      if (Array.isArray(s.cd_values) && s.cd_values.length) extras.push(`Cd=${Number(s.cd_values[0]).toFixed(3)}`);
      if (Array.isArray(s.parameter_ids)) {
        const idxSrp = s.parameter_ids.indexOf("srp.cr_area_to_mass_m2_per_kg");
        if (idxSrp >= 0 && Array.isArray(s.parameters)) extras.push(`Cr·A/m=${fmtSci(s.parameters[idxSrp], 3)}`);
      }
      if (box) {
        box.style.display = "block";
        box.innerHTML = `<strong>已读取定轨解</strong> (${escHtml(runDir)})<br />` +
          `体制: ${isCis ? "地月 (BCRS_REL)" : "近地 (GCRS)"} ｜ 历元: <code>${escHtml(s.epoch_utc || "-")}</code> ｜ 参考系: ${escHtml(frameLbl)}` +
          (extras.length ? ` ｜ ${escHtml(extras.join(" ｜ "))}` : "") +
          (vec.length >= 6 ? `<br />状态: [${vec.slice(0, 3).map(v => Number(v).toFixed(1)).join(", ")}, ${vec.slice(3, 6).map(v => Number(v).toFixed(3)).join(", ")}]` : "");
      }
      syncForecastRangeFromObs(false);
    }
  } catch (e) {
    if (box) box.style.display = "none";
  }
  showToast(`已选用定轨解: ${sel.value}`);
}

function previewObsFile() {
  const raw = document.getElementById("obs_file")?.value.trim() || "";
  if (!raw) { showToast("请先输入或选择观测文件"); return; }
  const first = raw.split(/[,;\r\n]+/).map(s => s.trim()).filter(Boolean)[0];
  if (!first) { showToast("请先输入有效的观测文件路径"); return; }
  openArtifactPreview(first);
}

function previewWarmSolution() {
  const p = document.getElementById("warm_start_json")?.value.trim() || "";
  if (!p) { showToast("请先选择或填写 fit.solution.json 路径"); return; }
  openArtifactPreview(p);
}

function closePreview() {
  const m = document.getElementById("previewModal");
  if (m) m.style.display = "none";
}

function downloadAllArtifactsZip() {
  if (!currentLoadedDir) { showToast("当前无可打包的运行目录"); return; }
  window.location.href = "/api/download-zip?dir=" + encodeURIComponent(currentLoadedDir);
}

async function copyShareUrl(dir) {
  if (!dir) { showToast("无可分享的算例目录"); return; }
  const u = new URL(window.location.origin + window.location.pathname);
  u.searchParams.set("run", dir);
  const url = u.toString();
  try {
    if (navigator.clipboard && window.isSecureContext) {
      await navigator.clipboard.writeText(url);
    } else {
      const ta = document.createElement("textarea");
      ta.value = url;
      ta.style.position = "fixed";
      ta.style.opacity = "0";
      document.body.appendChild(ta);
      ta.select();
      document.execCommand("copy");
      document.body.removeChild(ta);
    }
    showToast(`已复制算例分享链接: ${url}`);
  } catch {
    window.prompt("请复制以下算例分享链接：", url);
  }
}

function shareCurrentRun() {
  copyShareUrl(currentLoadedDir);
}

async function applyCurrentJobConfig() {
  if (!currentLoadedJobConfig) { showToast("该历史算例未保存 GUI 配置，可直接通过产物目录查看结果"); return; }
  await applyJobToForm(currentLoadedJobConfig, currentLoadedDir);
  showToast(`已将算例 ${currentLoadedDir} 的参数载入左侧配置面板`);
}

async function loadRunHistory() {
  const tbody = document.getElementById("historyTbody");
  try {
    const r = await apiFetch("/api/runs");
    const data = await r.json();
    const runs = data.runs || [];
    const warmSel = document.getElementById("warmHistorySelect");
    if (warmSel) {
      const prevW = warmSel.value;
      warmSel.innerHTML = `<option value="">选择已完成的定轨记录...</option>`;
      for (const run of runs) {
        if (run.has_solution && run.status === "ok") {
          const opt = document.createElement("option");
          opt.value = `${run.dir}/fit.solution.json`;
          const wStr = run.wrms != null ? `WRMS ${fmtSci(run.wrms, 2)}` : (run.converged ? "已收敛" : "已完成");
          const tgtTag = run.target_name ? ` · ${run.target_name}` : "";
          opt.textContent = `${run.dir}${tgtTag} (${wStr})`;
          warmSel.appendChild(opt);
        }
      }
      if (prevW) warmSel.value = prevW;
    }
    if (!runs.length) {
      tbody.innerHTML = `<tr><td colspan="7" style="color:var(--muted);">experiments/ 下暂无运行记录。</td></tr>`;
      return;
    }
    tbody.innerHTML = runs.map(run => {
      const stHtml = run.status === "ok"
        ? `<span class="status-text-ok">成功</span>`
        : (run.status === "failed" ? `<span class="status-text-err">失败</span>` : `<span class="status-text-muted">未知</span>`);
      const conv = run.converged === true
        ? `收敛${run.wrms != null ? " / " + fmtSci(run.wrms, 2) : ""}`
        : (run.converged === false ? "未收敛" : (run.has_orbit ? "星历预报" : "-"));
      const elap = run.elapsed_s != null ? `${Number(run.elapsed_s).toFixed(2)}s` : "-";
      const ownerTag = run.is_owner ? ` <span class="label-note">(我的)</span>` : "";
      const delBtn = run.can_delete
        ? `<button type="button" class="btn-link btn-link-danger" data-action="delete" data-dir="${escHtml(run.dir)}">删除</button>`
        : "";
      return `<tr>
        <td>${escHtml(run.dir)}${ownerTag}</td>
        <td>${escHtml(run.target_name || "-")}</td>
        <td style="color:var(--muted);">${escHtml(run.mtime_iso)}</td>
        <td>${stHtml}</td>
        <td>${escHtml(conv)}</td>
        <td>${elap}</td>
        <td style="text-align:right; white-space:nowrap;">
          <button type="button" class="btn-link" data-action="inspect" data-dir="${escHtml(run.dir)}">载入查看</button>
          <button type="button" class="btn-link" data-action="share" data-dir="${escHtml(run.dir)}">分享</button>
          ${delBtn}
        </td>
      </tr>`;
    }).join("");
  } catch (e) {
    tbody.innerHTML = `<tr><td colspan="7" style="color:var(--err);">加载失败: ${escHtml(e.message)}</td></tr>`;
  }
}

document.getElementById("historyTbody").addEventListener("click", (ev) => {
  const btn = ev.target.closest("button[data-action]");
  if (!btn) return;
  const dir = btn.dataset.dir;
  if (!dir) return;
  if (btn.dataset.action === "inspect") inspectHistoryRun(dir);
  else if (btn.dataset.action === "share") copyShareUrl(dir);
  else if (btn.dataset.action === "delete") deleteHistoryRun(dir);
});

function inspectHistoryRun(dir) {
  loadResults(dir, true);
  window.scrollTo({ top: 0, behavior: "smooth" });
  showToast(`已载入记录: ${dir}`);
}

async function deleteHistoryRun(dir) {
  if (!dir) return;
  if (!window.confirm(`确定要删除计算记录及对应文件夹 "${dir}" 吗？\n此操作不可恢复。`)) return;
  try {
    const r = await apiFetch("/api/runs/delete", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ dir }),
    });
    const data = await r.json().catch(() => ({}));
    if (!r.ok || !data.deleted) {
      showToast(`删除失败: ${data.error || r.statusText}`);
      return;
    }
    showToast(`已删除: ${data.dir || dir}`);
    if (currentLoadedDir && (currentLoadedDir === dir || currentLoadedDir === data.dir)) {
      clearResultsView();
    }
    await loadRunHistory();
  } catch (e) {
    showToast(`删除失败: ${e.message}`);
  }
}

/* ==================== THREE.JS REAL TEXTURED 3D EARTH & REAL-TIME ORBIT PLAYBACK ==================== */
function createSpacecraftMesh() {
  const g = new THREE.Group();
  const goldMli = new THREE.MeshStandardMaterial({ color: 0xd99b26, metalness: 0.72, roughness: 0.28 });
  const silverMat = new THREE.MeshStandardMaterial({ color: 0xdbe3ec, metalness: 0.85, roughness: 0.22 });
  const darkMetal = new THREE.MeshStandardMaterial({ color: 0x334155, metalness: 0.65, roughness: 0.4 });
  const solarCell = new THREE.MeshStandardMaterial({ color: 0x1e3a8a, metalness: 0.45, roughness: 0.2, emissive: 0x0f172a, emissiveIntensity: 0.25 });
  const dishMat = new THREE.MeshStandardMaterial({ color: 0xf8fafc, metalness: 0.2, roughness: 0.35, side: THREE.DoubleSide });
  const lensMat = new THREE.MeshStandardMaterial({ color: 0x0284c7, metalness: 0.9, roughness: 0.1 });

  // Octagonal MLI spacecraft bus (oriented along Z toward Earth via lookAt)
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.036, 0.04, 0.088, 8), goldMli);
  bus.rotation.x = Math.PI / 2;
  g.add(bus);

  // Forward structural collar + optical/science payload baffle
  const collar = new THREE.Mesh(new THREE.CylinderGeometry(0.03, 0.036, 0.016, 16), silverMat);
  collar.rotation.x = Math.PI / 2;
  collar.position.z = 0.05;
  g.add(collar);
  const lens = new THREE.Mesh(new THREE.CylinderGeometry(0.02, 0.02, 0.008, 16), lensMat);
  lens.rotation.x = Math.PI / 2;
  lens.position.z = 0.058;
  g.add(lens);

  // Aft thruster nozzle
  const nozzle = new THREE.Mesh(new THREE.CylinderGeometry(0.012, 0.024, 0.026, 16, 1, true), darkMetal);
  nozzle.rotation.x = Math.PI / 2;
  nozzle.position.z = -0.056;
  g.add(nozzle);

  // High-gain parabolic dish antenna on dorsal side (+Y)
  const mast = new THREE.Mesh(new THREE.CylinderGeometry(0.004, 0.004, 0.032, 8), silverMat);
  mast.position.set(0, 0.044, -0.01);
  g.add(mast);
  const dish = new THREE.Mesh(new THREE.SphereGeometry(0.032, 20, 10, 0, Math.PI * 2, 0, 0.72), dishMat);
  dish.position.set(0, 0.06, -0.01);
  dish.rotation.x = Math.PI * 0.85;
  g.add(dish);
  const feed = new THREE.Mesh(new THREE.CylinderGeometry(0.002, 0.003, 0.022, 8), silverMat);
  feed.position.set(0, 0.068, -0.004);
  feed.rotation.x = -0.3;
  g.add(feed);

  // Twin articulated solar array wings with metal frames & cell ribs
  for (const side of [-1, 1]) {
    const boom = new THREE.Mesh(new THREE.CylinderGeometry(0.0035, 0.0035, 0.04, 8), silverMat);
    boom.rotation.z = Math.PI / 2;
    boom.position.x = side * 0.052;
    g.add(boom);

    const frame = new THREE.Mesh(new THREE.BoxGeometry(0.15, 0.056, 0.004), silverMat);
    frame.position.x = side * 0.145;
    g.add(frame);

    const cells = new THREE.Mesh(new THREE.BoxGeometry(0.142, 0.048, 0.006), solarCell);
    cells.position.x = side * 0.145;
    g.add(cells);
  }
  return g;
}

function createSphericalSlrMesh() {
  const g = new THREE.Group();
  const body = new THREE.Mesh(
    new THREE.SphereGeometry(0.048, 28, 20),
    new THREE.MeshStandardMaterial({ color: 0xe2e8f0, metalness: 0.78, roughness: 0.25 })
  );
  g.add(body);
  // Fibonacci-distributed corner-cube retroreflectors
  const ccrMat = new THREE.MeshStandardMaterial({ color: 0x2563eb, metalness: 0.9, roughness: 0.1 });
  const ccrGeo = new THREE.CylinderGeometry(0.007, 0.007, 0.004, 12);
  const nPts = 26;
  const golden = Math.PI * (3 - Math.sqrt(5));
  for (let i = 0; i < nPts; i++) {
    const y = 1 - (i / (nPts - 1)) * 2;
    const r = Math.sqrt(Math.max(0, 1 - y * y));
    const th = golden * i;
    const pos = new THREE.Vector3(Math.cos(th) * r, y, Math.sin(th) * r).multiplyScalar(0.0475);
    const ccr = new THREE.Mesh(ccrGeo, ccrMat);
    ccr.position.copy(pos);
    ccr.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), pos.clone().normalize());
    g.add(ccr);
  }
  return g;
}

function initThreeScene() {
  const container = document.getElementById("orbitStage");
  if (!window.THREE || !container) return;

  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(42, 1, 0.05, 100);
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  renderer.setClearColor(0x000000, 0);
  container.innerHTML = "";
  container.appendChild(renderer.domElement);

  // Studio daylight lighting
  scene.add(new THREE.AmbientLight(0xffffff, 0.62));
  const hemi = new THREE.HemisphereLight(0xeef6ff, 0x94a3b8, 0.48);
  scene.add(hemi);
  const sun = new THREE.DirectionalLight(0xffffff, 0.95);
  sun.position.set(6, 4, 5);
  scene.add(sun);

  // Real NASA/Three.js Earth textures + cloud layer + atmosphere rim
  const texLoader = new THREE.TextureLoader();
  const earthMap = texLoader.load("/vendor/earth_atmos_2048.jpg");
  const earthSpec = texLoader.load("/vendor/earth_specular_2048.jpg");
  const cloudMap = texLoader.load("/vendor/earth_clouds_1024.png");
  threeCtx.moonTex = texLoader.load("/vendor/moon_1024.jpg");
  earthMap.anisotropy = renderer.capabilities.getMaxAnisotropy();

  const earthGeo = new THREE.SphereGeometry(1.0, 64, 48);
  const earthMat = new THREE.MeshPhongMaterial({
    map: earthMap,
    specularMap: earthSpec,
    specular: new THREE.Color(0x334155),
    shininess: 14,
  });
  const earthMesh = new THREE.Mesh(earthGeo, earthMat);
  scene.add(earthMesh);

  const cloudMesh = new THREE.Mesh(
    new THREE.SphereGeometry(1.012, 48, 36),
    new THREE.MeshLambertMaterial({ map: cloudMap, transparent: true, opacity: 0.45, depthWrite: false })
  );
  scene.add(cloudMesh);

  const atmoMesh = new THREE.Mesh(
    new THREE.SphereGeometry(1.055, 48, 36),
    new THREE.MeshBasicMaterial({ color: 0x60a5fa, transparent: true, opacity: 0.14, side: THREE.BackSide })
  );
  earthMesh.add(atmoMesh);

  const orbitGroup = new THREE.Group();
  scene.add(orbitGroup);

  const moonGroup = new THREE.Group();
  moonGroup.visible = false;
  scene.add(moonGroup);

  const scThreeAxis = createSpacecraftMesh();
  const scSphere = createSphericalSlrMesh();
  scSphere.visible = false;
  const spacecraft = new THREE.Group();
  spacecraft.add(scThreeAxis, scSphere);
  spacecraft.visible = false;
  scene.add(spacecraft);

  // Nadir projection line from spacecraft to Earth surface
  const nadirGeo = new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), new THREE.Vector3()]);
  const nadirLine = new THREE.Line(
    nadirGeo,
    new THREE.LineDashedMaterial({ color: 0x1d4ed8, dashSize: 0.04, gapSize: 0.03, transparent: true, opacity: 0.65 })
  );
  nadirLine.visible = false;
  scene.add(nadirLine);

  threeCtx.renderer = renderer;
  threeCtx.scene = scene;
  threeCtx.camera = camera;
  threeCtx.earthMesh = earthMesh;
  threeCtx.cloudMesh = cloudMesh;
  threeCtx.orbitGroup = orbitGroup;
  threeCtx.moonGroup = moonGroup;
  threeCtx.spacecraft = spacecraft;
  threeCtx.spacecraftThreeAxis = scThreeAxis;
  threeCtx.spacecraftSphere = scSphere;
  threeCtx.nadirLine = nadirLine;
  threeCtx.target = new THREE.Vector3(0, 0, 0);

  // Pointer drag (left=rotate, right or Shift+left=pan) + wheel zoom
  const dom = renderer.domElement;
  dom.addEventListener("contextmenu", (e) => e.preventDefault());
  dom.addEventListener("mousedown", (e) => {
    threeCtx.dragging = true;
    threeCtx.dragMode = (e.button === 2 || e.shiftKey) ? "pan" : "rotate";
    threeCtx.lastX = e.clientX;
    threeCtx.lastY = e.clientY;
  });
  window.addEventListener("mouseup", () => { threeCtx.dragging = false; });
  window.addEventListener("mousemove", (e) => {
    if (!threeCtx.dragging) return;
    const dx = e.clientX - threeCtx.lastX;
    const dy = e.clientY - threeCtx.lastY;
    threeCtx.lastX = e.clientX;
    threeCtx.lastY = e.clientY;
    if (threeCtx.dragMode === "pan") {
      if (threeCtx.followSat) {
        threeCtx.followSat = false;
        const fb = document.getElementById("followSatBtn");
        if (fb) fb.textContent = "跟随卫星: 关";
      }
      const panSpeed = threeCtx.radius * 0.0016;
      const forward = new THREE.Vector3().subVectors(threeCtx.target, threeCtx.camera.position).normalize();
      const right = new THREE.Vector3().crossVectors(forward, threeCtx.camera.up).normalize();
      const camUp = new THREE.Vector3().crossVectors(right, forward).normalize();
      threeCtx.target.addScaledVector(right, -dx * panSpeed);
      threeCtx.target.addScaledVector(camUp, dy * panSpeed);
    } else {
      threeCtx.theta -= dx * 0.008;
      threeCtx.phi = Math.max(0.12, Math.min(Math.PI - 0.12, threeCtx.phi - dy * 0.008));
    }
  });
  dom.addEventListener("wheel", (e) => {
    e.preventDefault();
    threeCtx.radius = Math.max(0.45, Math.min(28.0, threeCtx.radius * (e.deltaY > 0 ? 1.09 : 0.91)));
  }, { passive: false });

  window.addEventListener("resize", () => {
    resizeThreeRenderer();
    if (typeof lastSigmaPts !== "undefined" && document.getElementById("pane-sigma")?.classList.contains("active")) {
      drawSigmaChart(lastSigmaPts);
    }
    if (typeof lastTrackPts !== "undefined" && document.getElementById("pane-profile")?.classList.contains("active")) {
      drawProfileChart(lastTrackPts, lastTrackSummary);
    }
  });
  if (window.ResizeObserver) {
    new ResizeObserver(() => resizeThreeRenderer()).observe(container);
  }
  resizeThreeRenderer();
  threeCtx.lastFrameMs = performance.now();
  requestAnimationFrame(animateThree);
}

function resizeThreeRenderer() {
  const container = document.getElementById("orbitStage");
  if (!threeCtx.renderer || !container) return;
  const w = container.clientWidth;
  const h = container.clientHeight;
  if (!w || !h) return;
  threeCtx.camera.aspect = w / h;
  threeCtx.camera.updateProjectionMatrix();
  threeCtx.renderer.setSize(w, h, false);
}

function resetOrbitView() {
  threeCtx.theta = 0.72;
  threeCtx.phi = 1.08;
  threeCtx.radius = lastTrackSummary.is_cislunar ? 4.4 : 3.4;
  if (threeCtx.target) threeCtx.target.set(0, 0, 0);
  threeCtx.followSat = false;
  const fb = document.getElementById("followSatBtn");
  if (fb) fb.textContent = "跟随卫星: 关";
}

function toggleFollowSat() {
  threeCtx.followSat = !threeCtx.followSat;
  const fb = document.getElementById("followSatBtn");
  if (fb) fb.textContent = `跟随卫星: ${threeCtx.followSat ? "开" : "关"}`;
  if (!threeCtx.followSat && threeCtx.target) threeCtx.target.set(0, 0, 0);
}

function toggleEarthSpin() {
  threeCtx.earthSpin = !threeCtx.earthSpin;
  document.getElementById("earthSpinBtn").textContent = `地球自转: ${threeCtx.earthSpin ? "开" : "关"}`;
}

function togglePlayback() {
  threeCtx.playing = !threeCtx.playing;
  document.getElementById("playPauseBtn").textContent = threeCtx.playing ? "暂停" : "播放";
}

function onSpeedChange(val) {
  threeCtx.playSpeed = parseFloat(val) || 1.0;
}

function onScrubOrbit(val) {
  threeCtx.progress = Math.max(0, Math.min(1, parseFloat(val) / 1000.0));
  updateSpacecraftPose();
}

function updateOrbitHud() {
  const hud = document.getElementById("orbitHudInfo");
  const s = lastTrackSummary;
  if (!lastTrackPts.length) {
    hud.innerHTML = "选择左侧示例并开始计算，或点击下方历史记录加载 3D 轨道实时演示。";
    document.getElementById("playbackMeta").textContent = "等待星历数据";
    return;
  }
  const regimeLabel = s.is_cislunar ? "地月空间 (Cislunar)" : "近地空间 (Near-Earth)";
  const tgtPrefix = currentTargetName ? `<strong>${escHtml(currentTargetName)}</strong> · ` : "";
  hud.innerHTML = `
    ${tgtPrefix}<strong>${regimeLabel}</strong> (${escHtml(s.source_file || "")})<br />
    近地点 ${s.periapsis_alt_km ?? "-"} km / 远地点 ${s.apoapsis_alt_km ?? "-"} km / 跨度 ${s.span_days ?? "-"} 天
  `;
}

function disposeThreeGroup(group) {
  while (group.children.length > 0) {
    const ch = group.children[0];
    if (ch.geometry) ch.geometry.dispose();
    if (ch.material) {
      const mats = Array.isArray(ch.material) ? ch.material : [ch.material];
      for (const m of mats) m.dispose();
    }
    group.remove(ch);
  }
}

function updateThreeOrbit(pts, summary, moonPts = []) {
  if (!threeCtx.orbitGroup) return;
  disposeThreeGroup(threeCtx.orbitGroup);
  disposeThreeGroup(threeCtx.moonGroup);

  threeCtx.scenePoints = [];
  threeCtx.moonPoints = [];
  threeCtx.moonMesh = null;
  threeCtx.progress = 0.0;
  document.getElementById("orbitScrubber").value = "0";

  if (!pts || pts.length < 2) {
    threeCtx.spacecraft.visible = false;
    threeCtx.nadirLine.visible = false;
    threeCtx.moonGroup.visible = false;
    threeCtx.earthMesh.scale.setScalar(1.0);
    threeCtx.cloudMesh.scale.setScalar(1.0);
    return;
  }

  const EARTH_R_KM = 6378.137;
  const maxR = Math.max(summary.max_r_km || 8200, EARTH_R_KM * 1.15);
  // Map maxR -> 1.85 scene units; keep Earth visible even in Cislunar mode
  const kmToScene = 1.85 / maxR;
  const earthR = Math.max(EARTH_R_KM * kmToScene, 0.22);
  threeCtx.earthSceneR = earthR;
  threeCtx.earthMesh.scale.setScalar(earthR);
  threeCtx.cloudMesh.scale.setScalar(earthR);

  // Convert GCRS (x, y, z) -> Three.js (X=x, Y=z [North up], Z=-y)
  const rawVecs = pts.map(p => new THREE.Vector3(p.x_km * kmToScene, p.z_km * kmToScene, -p.y_km * kmToScene));
  threeCtx.scenePoints = rawVecs;

  // Smooth curve subdivision for coarse-step trajectories (e.g. 3600s Cislunar) so there are zero sharp corners
  let drawVecs = rawVecs;
  if (rawVecs.length >= 4 && rawVecs.length < 400) {
    const curve = new THREE.CatmullRomCurve3(rawVecs, false, "centripetal");
    drawVecs = curve.getPoints(Math.min(1600, rawVecs.length * 10));
  }

  const positions = [];
  const colors = [];
  const cStart = new THREE.Color(0x1d4ed8);
  const cEnd = new THREE.Color(0x7c3aed);
  const tmpCol = new THREE.Color();

  for (let i = 0; i < drawVecs.length; i++) {
    const v = drawVecs[i];
    positions.push(v.x, v.y, v.z);
    tmpCol.lerpColors(cStart, cEnd, i / (drawVecs.length - 1));
    colors.push(tmpCol.r, tmpCol.g, tmpCol.b);
  }

  const lineGeo = new THREE.BufferGeometry();
  lineGeo.setAttribute("position", new THREE.Float32BufferAttribute(positions, 3));
  lineGeo.setAttribute("color", new THREE.Float32BufferAttribute(colors, 3));
  const lineMat = new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: 0.85 });
  threeCtx.orbitGroup.add(new THREE.Line(lineGeo, lineMat));

  // Start (emerald) & End (violet) markers
  const mStart = new THREE.Mesh(
    new THREE.SphereGeometry(0.032, 16, 16),
    new THREE.MeshBasicMaterial({ color: 0x059669 })
  );
  mStart.position.copy(threeCtx.scenePoints[0]);
  const mEnd = new THREE.Mesh(
    new THREE.SphereGeometry(0.032, 16, 16),
    new THREE.MeshBasicMaterial({ color: 0x7c3aed })
  );
  mEnd.position.copy(threeCtx.scenePoints[threeCtx.scenePoints.length - 1]);
  threeCtx.orbitGroup.add(mStart, mEnd);

  // Cislunar Moon sphere + real DE442 lunar trajectory arc
  if (summary.is_cislunar) {
    if (Array.isArray(moonPts) && moonPts.length >= 2) {
      const mVecs = moonPts.map(p => new THREE.Vector3(p.x_km * kmToScene, p.z_km * kmToScene, -p.y_km * kmToScene));
      threeCtx.moonPoints = mVecs;
      let drawMoon = mVecs;
      if (mVecs.length >= 4 && mVecs.length < 300) {
        const mCurve = new THREE.CatmullRomCurve3(mVecs, false, "centripetal");
        drawMoon = mCurve.getPoints(Math.min(800, mVecs.length * 8));
      }
      const mGeo = new THREE.BufferGeometry().setFromPoints(drawMoon);
      const mLine = new THREE.Line(
        mGeo,
        new THREE.LineDashedMaterial({ color: 0x64748b, dashSize: 0.06, gapSize: 0.04, transparent: true, opacity: 0.75 })
      );
      mLine.computeLineDistances();
      threeCtx.moonGroup.add(mLine);
    } else {
      const moonDist = 384400 * kmToScene;
      const ringPts = [];
      for (let i = 0; i <= 96; i++) {
        const a = (i / 96) * Math.PI * 2;
        ringPts.push(new THREE.Vector3(moonDist * Math.cos(a), 0, moonDist * Math.sin(a)));
      }
      const ringGeo = new THREE.BufferGeometry().setFromPoints(ringPts);
      const ringLine = new THREE.Line(
        ringGeo,
        new THREE.LineDashedMaterial({ color: 0x94a3b8, dashSize: 0.08, gapSize: 0.06 })
      );
      ringLine.computeLineDistances();
      threeCtx.moonGroup.add(ringLine);
    }

    const moonSceneR = Math.max(1737.4 * kmToScene, 0.055);
    const moonMesh = new THREE.Mesh(
      new THREE.SphereGeometry(moonSceneR, 32, 24),
      new THREE.MeshPhongMaterial({ map: threeCtx.moonTex, shininess: 4 })
    );
    if (threeCtx.moonPoints.length) {
      moonMesh.position.copy(threeCtx.moonPoints[0]);
    } else {
      const moonDist = 384400 * kmToScene;
      moonMesh.position.set(moonDist * Math.cos(0.4), 0, moonDist * Math.sin(0.4));
    }
    moonMesh.rotation.y = Math.atan2(-moonMesh.position.z, -moonMesh.position.x);
    threeCtx.moonMesh = moonMesh;
    threeCtx.moonGroup.add(moonMesh);
    threeCtx.moonGroup.visible = true;
    threeCtx.radius = 4.4;
  } else {
    threeCtx.moonGroup.visible = false;
    threeCtx.radius = Math.max(2.9, earthR * 2.8);
  }

  threeCtx.spacecraft.visible = true;
  const satName = (document.getElementById("satellite_id")?.value || "").toUpperCase();
  const isSphericalSat = !summary.is_cislunar && /^(LAGEOS|AJISAI|STARLETTE|STELLA|LARES|ETALON|SPHERE)/.test(satName);
  if (threeCtx.spacecraftThreeAxis) threeCtx.spacecraftThreeAxis.visible = !isSphericalSat;
  if (threeCtx.spacecraftSphere) threeCtx.spacecraftSphere.visible = isSphericalSat;
  threeCtx.nadirLine.visible = !summary.is_cislunar;
  if (threeCtx.target) threeCtx.target.set(0, 0, 0);
  updateSpacecraftPose();
}

function gmstRadFromUtc(utcStr) {
  if (!utcStr) return null;
  let norm = utcStr.trim();
  if (!norm.endsWith("Z") && !/[+-]\d{2}:\d{2}$/.test(norm)) norm += "Z";
  const ms = Date.parse(norm);
  if (Number.isNaN(ms)) return null;
  const jd = ms / 86400000.0 + 2440587.5;
  const du = jd - 2451545.0;
  return 2.0 * Math.PI * ((0.7790572732640 + 1.00273781191135448 * du) % 1.0);
}

function updateSpacecraftPose() {
  const pts = threeCtx.scenePoints;
  if (!pts.length || !lastTrackPts.length) return;
  const f = threeCtx.progress * (pts.length - 1);
  const idx = Math.min(pts.length - 2, Math.floor(f));
  const frac = f - idx;

  const pos = new THREE.Vector3().lerpVectors(pts[idx], pts[idx + 1], frac);
  threeCtx.spacecraft.position.copy(pos);
  threeCtx.spacecraft.lookAt(0, 0, 0);
  // Keep spacecraft model well-proportioned across near-earth and cislunar scales
  const satScale = Math.max(0.55, Math.min(1.6, threeCtx.radius * 0.24));
  threeCtx.spacecraft.scale.setScalar(satScale);

  // Move Moon along its real DE442 GCRS trajectory and apply 1:1 tidal-lock rotation toward Earth
  if (threeCtx.moonMesh) {
    if (threeCtx.moonPoints.length >= 2) {
      const mf = threeCtx.progress * (threeCtx.moonPoints.length - 1);
      const mi = Math.min(threeCtx.moonPoints.length - 2, Math.floor(mf));
      const mfrac = mf - mi;
      threeCtx.moonMesh.position.lerpVectors(threeCtx.moonPoints[mi], threeCtx.moonPoints[mi + 1], mfrac);
    }
    const mp = threeCtx.moonMesh.position;
    threeCtx.moonMesh.rotation.y = Math.atan2(-mp.z, -mp.x);
  }

  if (threeCtx.nadirLine.visible) {
    const surf = pos.clone().normalize().multiplyScalar(threeCtx.earthSceneR);
    const posAttr = threeCtx.nadirLine.geometry.getAttribute("position");
    posAttr.setXYZ(0, pos.x, pos.y, pos.z);
    posAttr.setXYZ(1, surf.x, surf.y, surf.z);
    posAttr.needsUpdate = true;
    threeCtx.nadirLine.computeLineDistances();
  }

  const p0 = lastTrackPts[idx];
  const p1 = lastTrackPts[idx + 1] || p0;
  if (threeCtx.earthSpin && threeCtx.earthMesh && p0.utc) {
    const g0 = gmstRadFromUtc(p0.utc);
    const g1 = gmstRadFromUtc(p1.utc) ?? g0;
    if (g0 != null) {
      let dg = g1 - g0;
      if (dg < -Math.PI) dg += 2 * Math.PI;
      if (dg > Math.PI) dg -= 2 * Math.PI;
      const gmst = g0 + dg * frac;
      threeCtx.earthMesh.rotation.y = gmst;
      if (threeCtx.cloudMesh) threeCtx.cloudMesh.rotation.y = gmst + 0.04;
    }
  }
  const alt = (p0.alt_km ?? 0) + ((p1.alt_km ?? 0) - (p0.alt_km ?? 0)) * frac;
  const spd = (p0.speed_kms ?? 0) + ((p1.speed_kms ?? 0) - (p0.speed_kms ?? 0)) * frac;
  const dayStr = p0.day != null ? `T+${Number(p0.day).toFixed(2)}d` : "T+0.00d";
  const utc = (p0.utc || dayStr).replace("T", " ").replace(".000Z", "Z");
  document.getElementById("playbackMeta").textContent = `${utc} | 高度 ${alt.toFixed(1)} km | ${spd.toFixed(2)} km/s`;
}

function animateThree(nowMs) {
  requestAnimationFrame(animateThree);
  if (!threeCtx.renderer) return;
  const dtSec = Math.min(0.1, (nowMs - threeCtx.lastFrameMs) / 1000.0);
  threeCtx.lastFrameMs = nowMs;

  if (threeCtx.earthSpin && threeCtx.earthMesh && threeCtx.scenePoints.length < 2) {
    threeCtx.earthMesh.rotation.y += dtSec * 0.08;
    if (threeCtx.cloudMesh) threeCtx.cloudMesh.rotation.y += dtSec * 0.105;
    if (threeCtx.moonMesh) threeCtx.moonMesh.rotation.y += dtSec * 0.08;
  }

  if (threeCtx.playing && threeCtx.scenePoints.length >= 2) {
    threeCtx.progress = (threeCtx.progress + dtSec * 0.055 * threeCtx.playSpeed) % 1.0;
    document.getElementById("orbitScrubber").value = String(Math.round(threeCtx.progress * 1000));
    updateSpacecraftPose();
  }

  if (threeCtx.followSat && threeCtx.spacecraft.visible && threeCtx.target) {
    threeCtx.target.lerp(threeCtx.spacecraft.position, 0.22);
  }
  const tgt = threeCtx.target || new THREE.Vector3(0, 0, 0);
  const r = threeCtx.radius;
  const sinP = Math.sin(threeCtx.phi);
  threeCtx.camera.position.set(
    tgt.x + r * sinP * Math.cos(threeCtx.theta),
    tgt.y + r * Math.cos(threeCtx.phi),
    tgt.z + r * sinP * Math.sin(threeCtx.theta)
  );
  threeCtx.camera.lookAt(tgt);
  threeCtx.renderer.render(threeCtx.scene, threeCtx.camera);
}

/* ==================== CHARTS ==================== */
function getSvgChartSize(svg, fallbackW = 680, fallbackH = 260) {
  const rect = svg ? svg.getBoundingClientRect() : null;
  const W = Math.max(420, Math.round((rect && rect.width) || fallbackW));
  const H = Math.max(220, Math.round((rect && rect.height) || fallbackH));
  if (svg) svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  return { W, H };
}

function drawSigmaChart(pts) {
  const svg = document.getElementById("sigmaChart");
  const tip = document.getElementById("sigmaTooltip");
  tip.style.display = "none";
  svg.innerHTML = "";
  const { W, H } = getSvgChartSize(svg, 680, 260);
  const padL = 62, padR = 18, padT = 18, padB = 30;
  if (!pts.length) {
    svg.innerHTML = `<text x="${W/2}" y="${H/2}" text-anchor="middle" fill="#64748b" font-size="13">当前结果不含协方差序列 (纯预报模式仅输出星历)</text>`;
    return;
  }

  const seriesMeta = [
    { key: "s3d", color: "#1d4ed8", width: 2.3 },
    { key: "sr",  color: "#047857", width: 1.7 },
    { key: "st",  color: "#d97706", width: 1.7 },
    { key: "sn",  color: "#7c3aed", width: 1.7 },
  ].filter(s => visibleSigma[s.key]);

  const maxX = Math.max(...pts.map(p => p.day), 0.1);
  let maxY = 1e-4;
  for (const p of pts) {
    for (const s of seriesMeta) maxY = Math.max(maxY, p[s.key] || 0);
  }
  maxY *= 1.08;

  const xOf = (d) => padL + (d / maxX) * (W - padL - padR);
  const yOf = (v) => (H - padB) - (v / maxY) * (H - padT - padB);

  let grid = "";
  for (let i = 0; i <= 4; i++) {
    const gy = padT + (i / 4) * (H - padT - padB);
    const val = maxY * (1 - i / 4);
    grid += `<line x1="${padL}" y1="${gy.toFixed(1)}" x2="${W - padR}" y2="${gy.toFixed(1)}" stroke="#e2e8f0" />`;
    grid += `<text x="${padL - 8}" y="${(gy + 4).toFixed(1)}" text-anchor="end" fill="#526075" font-size="11.5">${fmtSci(val, 1)}</text>`;
  }
  for (let i = 0; i <= 4; i++) {
    const gx = padL + (i / 4) * (W - padL - padR);
    grid += `<text x="${gx.toFixed(1)}" y="${H - 8}" text-anchor="middle" fill="#526075" font-size="11.5">${(maxX * i / 4).toFixed(1)}d</text>`;
  }

  let paths = "";
  for (const s of seriesMeta) {
    const d = pts.map((p, i) => `${i === 0 ? "M" : "L"}${xOf(p.day).toFixed(1)},${yOf(p[s.key] || 0).toFixed(1)}`).join(" ");
    paths += `<path d="${d}" fill="none" stroke="${s.color}" stroke-width="${s.width}" stroke-linejoin="round" />`;
  }

  svg.innerHTML = `
    ${grid}
    <line x1="${padL}" y1="${H - padB}" x2="${W - padR}" y2="${H - padB}" stroke="#94a3b8" />
    <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${H - padB}" stroke="#94a3b8" />
    ${paths}
    <line id="sigmaCross" x1="0" y1="${padT}" x2="0" y2="${H - padB}" stroke="#1d4ed8" stroke-dasharray="3,3" opacity="0" />
    <rect id="sigmaOverlay" x="${padL}" y="${padT}" width="${W - padL - padR}" height="${H - padT - padB}" fill="transparent" />
  `;

  const overlay = document.getElementById("sigmaOverlay");
  const cross = document.getElementById("sigmaCross");
  overlay.addEventListener("mousemove", (ev) => {
    const rect = svg.getBoundingClientRect();
    if (!rect.width) return;
    const mx = ((ev.clientX - rect.left) / rect.width) * W;
    const dayTarget = Math.max(0, ((mx - padL) / (W - padL - padR)) * maxX);
    let best = pts[0], bestDist = Infinity;
    for (const p of pts) {
      const dist = Math.abs(p.day - dayTarget);
      if (dist < bestDist) { bestDist = dist; best = p; }
    }
    const cx = xOf(best.day);
    cross.setAttribute("x1", cx.toFixed(1));
    cross.setAttribute("x2", cx.toFixed(1));
    cross.setAttribute("opacity", "0.75");
    tip.style.display = "block";
    tip.style.left = Math.min(rect.width - 175, Math.max(12, ev.clientX - rect.left + 14)) + "px";
    tip.style.top = "20px";
    tip.innerHTML = `
      <div><strong>预报第 ${best.day.toFixed(2)} 天</strong></div>
      <div>3D: ${fmtSci(best.s3d, 3)} m</div>
      <div>R: ${fmtSci(best.sr, 3)} m / T: ${fmtSci(best.st, 3)} m / N: ${fmtSci(best.sn, 3)} m</div>
    `;
  });
  overlay.addEventListener("mouseleave", () => {
    cross.setAttribute("opacity", "0");
    tip.style.display = "none";
  });
}

function drawProfileChart(pts, summary) {
  const svg = document.getElementById("profileChart");
  svg.innerHTML = "";
  const { W, H } = getSvgChartSize(svg, 680, 260);
  const padL = 62, padR = 58, padT = 18, padB = 30;
  if (!pts.length) {
    svg.innerHTML = `<text x="${W/2}" y="${H/2}" text-anchor="middle" fill="#64748b" font-size="13">暂无轨道高度与速度剖面数据</text>`;
    return;
  }

  const svgPts = pts.length > 320 ? pts.filter((_, i) => i % Math.ceil(pts.length / 260) === 0 || i === pts.length - 1) : pts;
  const maxX = Math.max(...svgPts.map(p => p.day), 0.05);
  const alts = svgPts.map(p => p.alt_km);
  const spds = svgPts.map(p => p.speed_kms);
  let minAlt = Math.min(...alts), maxAlt = Math.max(...alts);
  if (Math.abs(maxAlt - minAlt) < 1e-3) { minAlt -= 1; maxAlt += 1; }
  let minSpd = Math.min(...spds), maxSpd = Math.max(...spds);
  if (Math.abs(maxSpd - minSpd) < 1e-4) { minSpd -= 0.1; maxSpd += 0.1; }

  const xOf = (d) => padL + (d / maxX) * (W - padL - padR);
  const yAlt = (v) => (H - padB) - ((v - minAlt) / (maxAlt - minAlt)) * (H - padT - padB);
  const ySpd = (v) => (H - padB) - ((v - minSpd) / (maxSpd - minSpd)) * (H - padT - padB);

  let grid = "";
  for (let i = 0; i <= 4; i++) {
    const gy = padT + (i / 4) * (H - padT - padB);
    const aVal = maxAlt - (i / 4) * (maxAlt - minAlt);
    const sVal = maxSpd - (i / 4) * (maxSpd - minSpd);
    grid += `<line x1="${padL}" y1="${gy.toFixed(1)}" x2="${W - padR}" y2="${gy.toFixed(1)}" stroke="#e2e8f0" />`;
    grid += `<text x="${padL - 8}" y="${(gy + 4).toFixed(1)}" text-anchor="end" fill="#1d4ed8" font-size="11">${aVal.toFixed(summary.is_cislunar ? 0 : 1)}</text>`;
    grid += `<text x="${W - padR + 8}" y="${(gy + 4).toFixed(1)}" text-anchor="start" fill="#be185d" font-size="11">${sVal.toFixed(2)}</text>`;
  }
  for (let i = 0; i <= 4; i++) {
    const gx = padL + (i / 4) * (W - padL - padR);
    grid += `<text x="${gx.toFixed(1)}" y="${H - 8}" text-anchor="middle" fill="#526075" font-size="11.5">${(maxX * i / 4).toFixed(2)}d</text>`;
  }

  const dAlt = svgPts.map((p, i) => `${i === 0 ? "M" : "L"}${xOf(p.day).toFixed(1)},${yAlt(p.alt_km).toFixed(1)}`).join(" ");
  const dSpd = svgPts.map((p, i) => `${i === 0 ? "M" : "L"}${xOf(p.day).toFixed(1)},${ySpd(p.speed_kms).toFixed(1)}`).join(" ");

  svg.innerHTML = `
    ${grid}
    <line x1="${padL}" y1="${H - padB}" x2="${W - padR}" y2="${H - padB}" stroke="#94a3b8" />
    <path d="${dAlt}" fill="none" stroke="#1d4ed8" stroke-width="2.1" />
    <path d="${dSpd}" fill="none" stroke="#be185d" stroke-width="1.8" stroke-dasharray="5,3" />
  `;
}

/* ==================== FILE BROWSER & UPLOAD ==================== */
async function openBrowse(fieldId) {
  browseTarget = fieldId;
  document.getElementById("browseModal").style.display = "grid";
  await loadBrowse(browseCwd || ".");
}
function closeBrowse() { document.getElementById("browseModal").style.display = "none"; }
function chooseCurrentDir() {
  if (browseTarget) document.getElementById(browseTarget).value = browseCwd;
  closeBrowse();
}

async function loadBrowse(path) {
  const list = document.getElementById("browseList");
  try {
    const r = await apiFetch("/api/browse?path=" + encodeURIComponent(path));
    const data = await r.json();
    if (!r.ok) {
      list.innerHTML = `<div class="browse-item" style="color:var(--err);">加载失败: ${escHtml(data.error || r.statusText)}</div>`;
      return;
    }
    browseCwd = data.cwd || ".";
    document.getElementById("browseCwd").textContent = browseCwd;
    list.innerHTML = "";
    for (const item of data.items || []) {
      const div = document.createElement("div");
      div.className = "browse-item";
      div.innerHTML = `
        <span>${item.is_dir ? "[目录] " : ""}${escHtml(item.name)}</span>
        <span style="color:var(--muted);">${item.is_dir ? "" : fmtBytes(item.size)}</span>
      `;
      div.onclick = () => {
        if (item.is_dir) loadBrowse(item.path);
        else {
          const target = browseTarget;
          const el = document.getElementById(target);
          if (target === "obs_file" && currentWorkflow() === "mixed_near_earth" && el.value.trim()) {
            const cur = el.value.split(/[,;\r\n]+/).map(s => s.trim()).filter(Boolean);
            if (!cur.includes(item.path)) cur.push(item.path);
            el.value = cur.join(", ");
          } else {
            el.value = item.path;
          }
          closeBrowse();
          if (target === "obs_file") {
            renderObsMultiBox();
            scanObsSpan(false, true);
          }
        }
      };
      list.appendChild(div);
    }
  } catch (e) {
    list.innerHTML = `<div class="browse-item" style="color:var(--err);">请求异常: ${escHtml(e.message)}</div>`;
  }
}

function triggerUpload(fieldId) {
  uploadTarget = fieldId;
  document.getElementById("hiddenUploadInput").click();
}

async function handleFileUpload(ev) {
  const files = Array.from(ev.target.files || []);
  if (!files.length || !uploadTarget) return;
  const uploadedPaths = [];
  for (const file of files) {
    showToast(`正在上传 ${file.name}...`);
    try {
      const r = await apiFetch("/api/upload", {
        method: "POST",
        headers: { "X-Filename": encodeURIComponent(file.name) },
        body: file,
      });
      const res = await r.json();
      if (!r.ok) { showToast("上传失败: " + (res.error || r.status)); continue; }
      uploadedPaths.push(res.path);
    } catch (e) {
      showToast("上传出错: " + e.message);
    }
  }
  if (uploadedPaths.length) {
    const el = document.getElementById(uploadTarget);
    if (uploadTarget === "obs_file" && (uploadedPaths.length > 1 || (currentWorkflow() === "mixed_near_earth" && el.value.trim()))) {
      const cur = el.value.split(/[,;\r\n]+/).map(s => s.trim()).filter(Boolean);
      for (const p of uploadedPaths) {
        if (!cur.includes(p)) cur.push(p);
      }
      el.value = cur.join(", ");
    } else {
      el.value = uploadedPaths[0];
    }
    showToast(`已上传 ${uploadedPaths.length} 个文件`);
    if (uploadTarget === "obs_file") {
      renderObsMultiBox();
      scanObsSpan(false, true);
    }
  }
  ev.target.value = "";
}

/* ==================== ADAPTIVE OBS CALENDAR & FORECAST RANGE ==================== */
let obsSpanData = null;
let obsCalYear = 0;
let obsCalMonth = 0;
let obsClickPhase = 0;

function addDaysToIsoDate(dateStr, days) {
  if (!dateStr) return "";
  const d = new Date(dateStr + "T00:00:00Z");
  if (Number.isNaN(d.getTime())) return "";
  d.setUTCDate(d.getUTCDate() + Math.round(days));
  return d.toISOString().slice(0, 10);
}

function diffDaysIso(startStr, endStr) {
  if (!startStr || !endStr) return null;
  const a = new Date(startStr + "T00:00:00Z");
  const b = new Date(endStr + "T00:00:00Z");
  if (Number.isNaN(a.getTime()) || Number.isNaN(b.getTime())) return null;
  return (b.getTime() - a.getTime()) / 86400000;
}

function getObsFileList() {
  const raw = document.getElementById("obs_file")?.value || "";
  return raw.split(/[,;\r\n]+/).map(s => s.trim()).filter(Boolean);
}

function setObsFileList(files, rescan = true) {
  const el = document.getElementById("obs_file");
  if (!el) return;
  el.value = files.join(", ");
  renderObsMultiBox();
  if (rescan) scanObsSpan(false, false);
}

function renderObsMultiBox() {
  const box = document.getElementById("obsMultiBox");
  const listEl = document.getElementById("obsMultiList");
  const cntEl = document.getElementById("obsMultiCount");
  if (!box || !listEl || !cntEl) return;
  const files = getObsFileList();
  if (files.length <= 1) {
    box.style.display = "none";
    listEl.innerHTML = "";
    return;
  }
  box.style.display = "block";
  cntEl.textContent = `已选 ${files.length} 个观测文件`;
  listEl.innerHTML = files.map((fp, idx) => {
    const base = fp.split(/[\\/]/).pop() || fp;
    return `<div class="obs-multi-item">
      <label class="obs-multi-label" title="${escHtml(fp)}">
        <input type="checkbox" class="obs-file-chk" data-idx="${idx}" />
        <span>${escHtml(base)}</span>
      </label>
      <button type="button" class="obs-multi-del" onclick="removeObsFileAt(${idx})" title="移除此文件">×</button>
    </div>`;
  }).join("");
}

function toggleSelectAllObsFiles() {
  const chks = Array.from(document.querySelectorAll("#obsMultiList .obs-file-chk"));
  if (!chks.length) return;
  const allChecked = chks.every(c => c.checked);
  chks.forEach(c => { c.checked = !allChecked; });
}

function removeSelectedObsFiles() {
  const chks = Array.from(document.querySelectorAll("#obsMultiList .obs-file-chk"));
  const rmIdx = new Set(chks.filter(c => c.checked).map(c => Number(c.dataset.idx)));
  if (!rmIdx.size) { showToast("请先勾选要移除的观测文件"); return; }
  const files = getObsFileList().filter((_, idx) => !rmIdx.has(idx));
  setObsFileList(files, true);
  showToast(`已移除 ${rmIdx.size} 个观测文件，剩余 ${files.length} 个`);
}

function removeObsFileAt(idx) {
  const files = getObsFileList().filter((_, i) => i !== idx);
  setObsFileList(files, true);
}

function clearAllObsFiles() {
  setObsFileList([], true);
  showToast("已清空全部观测文件");
}

function initObsAndForecastControls() {
  const obsInput = document.getElementById("obs_file");
  if (obsInput) {
    obsInput.addEventListener("input", renderObsMultiBox);
    obsInput.addEventListener("change", () => { renderObsMultiBox(); scanObsSpan(false, false); });
  }
  renderObsMultiBox();

  const sEl = document.getElementById("obs_start_date");
  const eEl = document.getElementById("obs_end_date");
  if (sEl) sEl.addEventListener("change", () => {
    if (!/^\d{4}-\d{2}-\d{2}$/.test(sEl.value)) return;
    if (eEl.value && sEl.value > eEl.value) eEl.value = sEl.value;
    const [yr, mo] = sEl.value.split("-").map(Number);
    obsCalYear = yr; obsCalMonth = mo;
    obsClickPhase = 0;
    renderObsCalendar();
    syncForecastRangeFromObs(false);
  });
  if (eEl) eEl.addEventListener("change", () => {
    if (!/^\d{4}-\d{2}-\d{2}$/.test(eEl.value)) return;
    if (sEl.value && eEl.value < sEl.value) sEl.value = eEl.value;
    const [yr, mo] = eEl.value.split("-").map(Number);
    obsCalYear = yr; obsCalMonth = mo;
    obsClickPhase = 0;
    renderObsCalendar();
    syncForecastRangeFromObs(false);
  });

  const fcDaysEl = document.getElementById("forecast_days");
  const fcEndEl = document.getElementById("forecast_end_date");
  const fcStartEl = document.getElementById("forecast_start_utc");
  const fcStartDateEl = document.getElementById("forecast_start_date");
  const epManualEl = document.getElementById("epoch_utc");
  const epTleEl = document.getElementById("tle_epoch_utc");
  if (fcStartEl) {
    fcStartEl.addEventListener("input", () => {
      if (fcStartDateEl) {
        const m = fcStartEl.value.trim().match(/^(\d{4}-\d{2}-\d{2})/);
        fcStartDateEl.value = m ? m[1] : "";
      }
      syncForecastRangeFromObs(false);
    });
    fcStartEl.addEventListener("change", () => syncForecastRangeFromObs(false));
  }
  if (fcStartDateEl && fcStartEl) {
    fcStartDateEl.addEventListener("change", () => {
      const v = fcStartDateEl.value;
      if (/^\d{4}-\d{2}-\d{2}$/.test(v)) {
        const yr = parseInt(v.slice(0, 4), 10);
        if (yr < 1970) return;
        fcStartEl.value = `${v}T00:00:00.000Z`;
      } else {
        fcStartEl.value = "";
      }
      syncForecastRangeFromObs(false);
    });
  }
  for (const el of [epManualEl, epTleEl]) {
    if (el) {
      el.addEventListener("input", () => { if (primaryMode === "forecast") syncForecastRangeFromObs(false); });
      el.addEventListener("change", () => { if (primaryMode === "forecast") syncForecastRangeFromObs(false); });
    }
  }
  if (fcDaysEl) fcDaysEl.addEventListener("input", () => syncForecastRangeFromObs(false));
  const outStepEl = document.getElementById("output_step_seconds");
  if (outStepEl) outStepEl.addEventListener("input", () => syncForecastRangeFromObs(false));
  if (fcEndEl) fcEndEl.addEventListener("change", () => {
    const baseEnd = getForecastAnchorDate();
    if (!baseEnd || !fcEndEl.value) return;
    const d = diffDaysIso(baseEnd, fcEndEl.value);
    if (d !== null) {
      fcDaysEl.value = String(primaryMode === "forecast" ? d : Math.max(0, d));
    }
  });
}

function getForecastAnchorDate() {
  const customStart = document.getElementById("forecast_start_utc")?.value.trim() || "";
  const mCustom = customStart.match(/^(\d{4}-\d{2}-\d{2})/);
  if (mCustom) return mCustom[1];
  if (primaryMode === "forecast") {
    const epSrc = initSource === "warm_json"
      ? lastWarmEpochUtc
      : (initSource === "auto_tle"
        ? document.getElementById("tle_epoch_utc")?.value.trim()
        : document.getElementById("epoch_utc")?.value.trim());
    const mEp = (epSrc || "").match(/^(\d{4}-\d{2}-\d{2})/);
    return mEp ? mEp[1] : "";
  }
  const eVal = document.getElementById("obs_end_date")?.value;
  if (eVal) return eVal;
  if (obsSpanData && obsSpanData.ok && obsSpanData.last_date) return obsSpanData.last_date;
  return "";
}

function syncForecastRangeFromObs(resetTo7Days) {
  const customStart = document.getElementById("forecast_start_utc")?.value.trim() || "";
  const anchor = getForecastAnchorDate();
  const disp = document.getElementById("forecast_start_display");
  const fcDaysEl = document.getElementById("forecast_days");
  const fcEndEl = document.getElementById("forecast_end_date");
  const fcStartDateEl = document.getElementById("forecast_start_date");
  if (!disp || !fcDaysEl || !fcEndEl) return;

  if (!anchor) {
    disp.textContent = primaryMode === "forecast" ? "默认: 延续初值历元" : "默认: 定轨观测最后一刻";
    fcEndEl.value = "";
    if (fcStartDateEl) fcStartDateEl.removeAttribute("min");
    fcEndEl.removeAttribute("min");
    return;
  }
  if (fcStartDateEl) fcStartDateEl.removeAttribute("min");
  if (primaryMode === "forecast") {
    fcEndEl.removeAttribute("min");
  } else {
    fcEndEl.min = anchor;
  }
  const stepVal = parseFloat(document.getElementById("output_step_seconds")?.value || "120");
  const isBack = (primaryMode === "forecast") && (stepVal < 0 || parseFloat(fcDaysEl.value || "0") < 0 || (customStart && lastWarmEpochUtc && customStart < lastWarmEpochUtc));
  if (primaryMode === "forecast") {
    disp.textContent = customStart
      ? `${isBack ? "反向回溯" : "自定义起点"}: ${customStart}`
      : `${stepVal < 0 ? "反向步长" : "默认初值历元"}: ${lastWarmEpochUtc || anchor}`;
  } else {
    const obsLastVal = (obsSpanData && obsSpanData.ok && anchor === obsSpanData.last_date && !customStart)
      ? obsSpanData.last_utc
      : (customStart || `${anchor}T23:59:59Z`);
    disp.textContent = customStart ? `自定义起点: ${obsLastVal}` : `默认最后一刻: ${obsLastVal}`;
  }

  if (resetTo7Days) {
    fcDaysEl.value = "7.0";
  }
  let days = parseFloat(fcDaysEl.value || "7");
  if (primaryMode !== "forecast") days = Math.max(0, days);
  if (primaryMode === "forecast" && stepVal < 0 && days > 0) days = -days;
  fcEndEl.value = Number.isNaN(days) ? "" : addDaysToIsoDate(anchor, days);
}

async function scanObsSpan(keepExistingFcDays = false, notifyOnError = true) {
  const obsPath = document.getElementById("obs_file")?.value.trim();
  const panel = document.getElementById("obsSpanPanel");
  const sEl = document.getElementById("obs_start_date");
  const eEl = document.getElementById("obs_end_date");
  const scanBtn = document.getElementById("obsScanBtn");
  if (!obsPath) {
    obsSpanData = null;
    if (sEl) sEl.value = "";
    if (eEl) eEl.value = "";
    if (panel) panel.style.display = "none";
    syncForecastRangeFromObs(false);
    if (notifyOnError) showToast("请先输入或选择观测文件");
    return;
  }
  if (scanBtn) { scanBtn.disabled = true; scanBtn.textContent = "扫描中..."; }
  try {
    const r = await apiFetch("/api/obs-span", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ obs_file: obsPath, mode: currentWorkflow() }),
    });
    const data = await r.json();
    if (!r.ok || !data.ok) {
      obsSpanData = null;
      if (sEl) sEl.value = "";
      if (eEl) eEl.value = "";
      if (panel) panel.style.display = "none";
      syncForecastRangeFromObs(false);
      if (notifyOnError) showToast(data.error || "未能解析观测时间范围");
      return;
    }
    obsSpanData = data;
    const [yr, mo] = data.first_date.split("-").map(Number);
    obsCalYear = yr;
    obsCalMonth = mo;
    obsClickPhase = 0;

    sEl.min = data.first_date; sEl.max = data.last_date; sEl.value = data.first_date;
    eEl.min = data.first_date; eEl.max = data.last_date; eEl.value = data.last_date;

    if (panel) panel.style.display = "block";
    renderObsCalendar();
    syncForecastRangeFromObs(!keepExistingFcDays);
    if (notifyOnError) showToast(`已扫描: ${data.first_date} ~ ${data.last_date} (${data.total_points} 点)`);
  } catch (e) {
    obsSpanData = null;
    if (sEl) sEl.value = "";
    if (eEl) eEl.value = "";
    if (panel) panel.style.display = "none";
    syncForecastRangeFromObs(false);
    if (notifyOnError) showToast("扫描观测范围失败: " + e.message);
  } finally {
    if (scanBtn) { scanBtn.disabled = false; scanBtn.textContent = "扫描"; }
  }
}

function resetObsSpanSelection() {
  if (!obsSpanData || !obsSpanData.ok) return;
  document.getElementById("obs_start_date").value = obsSpanData.first_date;
  document.getElementById("obs_end_date").value = obsSpanData.last_date;
  const [yr, mo] = obsSpanData.first_date.split("-").map(Number);
  obsCalYear = yr;
  obsCalMonth = mo;
  obsClickPhase = 0;
  renderObsCalendar();
  syncForecastRangeFromObs(true);
}

function shiftObsCalMonth(delta) {
  if (!obsCalYear || !obsCalMonth) return;
  obsCalMonth += delta;
  if (obsCalMonth < 1) { obsCalMonth = 12; obsCalYear -= 1; }
  if (obsCalMonth > 12) { obsCalMonth = 1; obsCalYear += 1; }
  renderObsCalendar();
}

function onClickObsDate(dateStr) {
  const sEl = document.getElementById("obs_start_date");
  const eEl = document.getElementById("obs_end_date");
  if (obsClickPhase === 0) {
    sEl.value = dateStr;
    eEl.value = dateStr;
    obsClickPhase = 1;
  } else {
    const a = sEl.value || dateStr;
    if (dateStr < a) {
      sEl.value = dateStr;
      eEl.value = a;
    } else {
      sEl.value = a;
      eEl.value = dateStr;
    }
    obsClickPhase = 0;
  }
  renderObsCalendar();
  syncForecastRangeFromObs(false);
}

function renderObsCalendar() {
  if (!obsSpanData || !obsSpanData.ok) return;
  const grid = document.getElementById("obsCalGrid");
  const lbl = document.getElementById("obsCalMonthLabel");
  const sum = document.getElementById("obsSpanSummary");
  if (!grid || !lbl || !sum) return;

  lbl.textContent = `${obsCalYear}年${String(obsCalMonth).padStart(2, "0")}月`;
  const sDate = document.getElementById("obs_start_date").value || obsSpanData.first_date;
  const eDate = document.getElementById("obs_end_date").value || obsSpanData.last_date;
  const counts = obsSpanData.daily_counts || {};

  let selPts = 0;
  let selDays = 0;
  for (const [d, c] of Object.entries(counts)) {
    if (d >= sDate && d <= eDate) {
      selPts += c;
      selDays += 1;
    }
  }
  const spanDays = (diffDaysIso(sDate, eDate) ?? 0) + 1;
  sum.textContent = `全文件 ${obsSpanData.first_date} ~ ${obsSpanData.last_date} (${obsSpanData.total_points}点) ｜ 已选 ${spanDays}天 (${selDays}个有数据日, ${selPts}点)`;

  const firstWeekday = (new Date(Date.UTC(obsCalYear, obsCalMonth - 1, 1)).getUTCDay() + 6) % 7; // Mon=0..Sun=6
  const daysInMonth = new Date(Date.UTC(obsCalYear, obsCalMonth, 0)).getUTCDate();
  const cells = [];
  for (let i = 0; i < firstWeekday; i++) {
    cells.push(`<div class="obs-cal-cell is-empty"></div>`);
  }
  for (let day = 1; day <= daysInMonth; day++) {
    const ds = `${obsCalYear}-${String(obsCalMonth).padStart(2, "0")}-${String(day).padStart(2, "0")}`;
    const cnt = counts[ds] || 0;
    const inSpanBounds = ds >= obsSpanData.first_date && ds <= obsSpanData.last_date;
    const inSel = ds >= sDate && ds <= eDate;
    const isStart = ds === sDate;
    const isEnd = ds === eDate;
    const cls = ["obs-cal-cell"];
    if (cnt > 0 || inSpanBounds) cls.push("has-data");
    if (inSel) cls.push("in-range");
    if (isStart) cls.push("is-start");
    if (isEnd) cls.push("is-end");
    const clickable = (cnt > 0 || inSpanBounds) ? `onclick="onClickObsDate('${ds}')"` : "";
    const cntHtml = cnt > 0 ? `<span class="cal-cnt">${cnt}</span>` : `<span class="cal-cnt">-</span>`;
    cells.push(`<button type="button" class="${cls.join(" ")}" ${clickable}>${day}${cntHtml}</button>`);
  }
  grid.innerHTML = cells.join("");
}

init();
