# Scientific data fixtures

Fixtures in this directory are deliberately small, offline subsets of
versioned upstream products. Every numerical data file has a sidecar manifest
that fixes its source, release, byte size, SHA-256 digest, conventions, units,
reference frame, time scale, and validity interval.

## JPL DE442 planetary/lunar ephemeris

`ephemerides/DE442.type2.fixture.bsp` is a 17,408-byte, one-month extraction
covering 2025-01-01 through 2025-02-01 TDB from the official `de442s.bsp`.
DE442s is the short-coverage DE442 kernel (1849--2150), not a lower-precision
model. The fixture retains all 14 body segments required to exercise the
strict DAF/SPK Type-2 reader and Earth-centered Sun/Moon composition.

- official DE442s byte size: `32,701,440`;
- official DE442s MD5: `CC49327E06088124C0E39D8DDE9F0B58`;
- downloaded DE442s SHA-256:
  `54D97562A5B094D298B1B8EAFA5A2E17E3E010CE85E1A366D07F003AD159323C`;
- official NAIF SPKMERGE 3.4 SHA-256:
  `160B8EEB92AC521A11D3D598405603BAD48904EF2B4298C4A28304844BE7F982`;
- official NAIF leap-second kernel SHA-256:
  `678E32BDB5A744117A467CD9601CD6B373F0E9BC9BBDE1371D5EEE39600A039B`;
- official NAIF COMMNT SHA-256:
  `5041CBE3E06F52F1549B47D778FBFFB60891FC4202663528EBE1C355C704E90B`;
- committed fixture SHA-256:
  `19CC773C60B966BD1BF47478717F6F77D4439EBE412DCFFD0D8AA709F3244820`.

SPKMERGE always embeds its merge command, timestamp, log path, and absolute
paths. The extractor excludes source comments and then invokes the official
hash-pinned COMMNT utility to remove that automatically generated log. Its
`-Check` mode writes to a fresh temporary path and must still reproduce the
committed bytes:

```powershell
.\tools\reference\extract-de442-type2-fixture.ps1 `
  -SourceKernel C:\path\de442s.bsp `
  -Spkmerge C:\path\spkmerge.exe `
  -LeapSecondsKernel C:\path\naif0012.tls `
  -CommentUtility C:\path\commnt.exe `
  -Check
.\tools\reference\generate-de442-negative-controls.ps1 -Check
```

The DE442 Sun and Moon mass parameters are taken from the official technical
comments and converted from km3/s2 to m3/s2:
`1.32712440041253311e20` and `4.902800104e12`, respectively. They are bound by
the typed third-body bridge; the generic equation API remains available for
independent numerical testing.

`baselines/de442-jpl-testpo.txt` retains two selected coordinates from the
official JPL test file. The complete upstream artifacts are independently
locked by:

- `header.442` SHA-256
  `6218DA631CDA46FF03B33B40B2271E4D333BDE2AB66463DFA6542B7F35DC88AB`;
- `testpo.442` SHA-256
  `4C088BA7C75903F4573D99B5AB34AA205B1B91791FB8F3C0AF0F43334033AA93`;
- official Fortran `testeph.f` SHA-256
  `18F32F073C1A345850D9DEEBC8B53B06C83A386C066B566F65001B51ADEB7120`.

Verify downloaded upstream artifacts with:

```powershell
.\tools\reference\verify-de442-upstream.ps1 `
  -KernelPath C:\path\de442s.bsp `
  -HeaderPath C:\path\header.442 `
  -TestpoPath C:\path\testpo.442 `
  -TestephPath C:\path\testeph.f
```

Set `UTOPIA_NG_FULL_DE442_MANIFEST` to a verified manifest beside the external
complete `de442s.bsp` to enable the full-kernel JPL testpo regression. The
ordinary suite always verifies the committed fixture, byte-order/type negative
controls, SOFA Fortran TDB conversion, and the independent Decimal(80)
third-body oracle.

## Finite-disk solar radiation pressure

`radiation/IAU2015B3_NAIF_PCK00011.constants` is a nine-field derived
constants payload for the spherical finite-disk/cannonball SRP baseline. Its
manifest pins:

- the IAU 2012 Resolution B2 exact astronomical unit,
  `149597870700 m`;
- the exact SI speed of light;
- the IAU 2015 Resolution B3 nominal total solar irradiance,
  `1361 W m-2`, nominal solar radius, and nominal Earth equatorial radius;
- the NAIF PCK00011 spherical Moon radius, `1737.4 km`;
- the retrieved IAU B3 PDF SHA-256
  `21644E136A12FE301FC29398433A60DCF1E810B85B14934F8B8499956FD8E4A1`;
- the retrieved NAIF PCK00011 SHA-256
  `3DFF7B1DBECEAA01F25467767D3FA25816051C85D162D1EDF04ACB310EE28BB1`.

The PCK URI and SHA are fields in the immutable payload, not merely prose in
the manifest; the strict loader compares both before exposing the constants.
The manifest-backed loader first pins the IAU/NAIF provider, model, release,
source URI, local payload SHA-256, upstream PDF SHA-256, signal class, and
model role. It then opens the constants payload exactly once as an unformatted
stream and uses the same retained bytes for size/EOF/SHA-256, strict-ASCII,
and nine-field parsing. Failure publishes an empty constants object. The
same-size tamper fixture changes only the nominal irradiance while preserving
all 382 payload bytes, proving that a size-preserving replacement is rejected
before any physical constant can escape.

The one-AU radiation pressure is computed as nominal irradiance divided by
the exact speed of light. It is not reconstructed from the independently
rounded nominal solar luminosity. The Earth radius is explicitly the IAU B3
nominal equatorial radius used as the documented opaque spherical profile; it
is neither called WGS84 nor silently treated as an ellipsoid or as an upper
bound on the real Earth.

`baselines/srp-finite-disk-mpmath.txt` is reproduced by an independent
`mpmath 1.3.0` celestial-sphere interval union and adaptive quadrature at
80 decimal digits:

```powershell
C:\Anaconda3\python.exe .\tools\reference\generate-srp-oracle.py `
  --check --baseline .\data\baselines\srp-finite-disk-mpmath.txt
```

The oracle covers an off-axis single partial eclipse, a small-Sun/large-Earth
LEO-scale partial eclipse, overlapping dual occultors, the one-AU pressure,
and a cannonball acceleration. Production tests additionally cover clear,
total, annular, identical-cap union, invalid geometry, scalar/batch equality,
and the typed DE442 bridge.

`baselines/box-wing-srp-mpmath.txt` is reproduced independently with
`mpmath 1.3.0` at 80 decimal digits:

```powershell
C:\Anaconda3\python.exe .\tools\reference\generate-box-wing-srp-oracle.py `
  --check --baseline .\data\baselines\box-wing-srp-mpmath.txt
```

It evaluates the NASA flat-plate momentum balance without importing
production code. The sign and optical-coefficient convention follows
[NASA/TP-20220014814, equation 120](https://ntrs.nasa.gov/api/citations/20220014814/downloads/NASA%20TP%2020220014814%20final.pdf)
and the equivalent
[NASA NRHO flat-plate formulation, equation 2](https://ntrs.nasa.gov/api/citations/20220010382/downloads/NRHO_SRP.pdf).
The vectors cover black, ideal-specular, and
Lambert-diffuse normal incidence, an inclined mirror, mixed optical
coefficients with partial visibility and non-unit solar distance, and a
three-macrofacet compensated sum. Production tests separately cover one-sided
back/grazing behavior, explicit opposite faces, proper-rotation validation,
atomic batch failure, extreme finite inputs, scalar/batch identity, DE442
Sun/Moon acquisition, eclipse regimes, equivalent two-part TDB splits, and
full constants/ephemeris provenance.

`baselines/finite-disk-direction-mpmath.txt` independently evaluates the
direction moments and mixed-optics force for the finite-disk panel API with
`mpmath 1.3.0` at 80 decimal digits:

```powershell
C:\Anaconda3\python.exe `
  .\tools\reference\generate-finite-disk-direction-oracle.py `
  --check `
  --baseline .\data\baselines\finite-disk-direction-mpmath.txt
```

The oracle uses adaptive polar quadrature and independently written analytic
azimuth primitives; it imports no production UTOPIA module. It covers an
off-axis partial eclipse and a dual-occultor case where the solar center is
behind the panel horizon. Production tests additionally pin analytic clear,
horizon, and annular cases, occultor-order invariance, optical branch forces,
scalar/batch identity, and DE442 provenance.

## Earth albedo and infrared radiation pressure

`baselines/earth-radiation-pressure-mpmath.txt` is generated independently
with `mpmath 1.3.0` at 80 decimal digits:

```powershell
C:\Anaconda3\python.exe `
  .\tools\reference\generate-earth-radiation-oracle.py `
  --check --baseline .\data\baselines\earth-radiation-pressure-mpmath.txt
```

The oracle evaluates the explicit physical contract without importing
production Fortran: a spherical Earth, a uniform Lambertian Bond albedo of
0.3, a uniform outgoing infrared flux of 239 W m-2, the IAU/NAIF AU/TSI/c
constants, and the fixed 16-by-64 surface quadrature. The production provider
reports albedo and infrared power fluxes and accelerations separately and
rejects spacecraft positions inside the Earth atomically in its batch API.
This fixture is a deterministic baseline for the uniform provider; it is not
a claim that a static global map is the final operational radiation product.

## Explicit-density atmospheric drag

`baselines/atmospheric-drag-decimal.txt` is reproduced by an independent
Python `decimal` calculation at 80 digits:

```powershell
C:\Anaconda3\python.exe `
  .\tools\reference\generate-atmospheric-drag-oracle.py `
  --check --baseline .\data\baselines\atmospheric-drag-decimal.txt
```

It directly evaluates two three-dimensional relative-flow cases, dynamic
pressure, cannonball acceleration, density/drag/area-to-mass sensitivities,
and every analytic velocity-Jacobian component. Production tests add zero
density, zero relative flow, invalid and overflowing inputs, empty batches,
atomic shape failure, and bitwise scalar/batch equality.

The drag force does not construct an atmosphere velocity implicitly. The
SOFA-backed `utopia_ng_atmosphere_kinematics` adapter transforms an ITRS
position and neutral wind using the frame service's `R` and `Rdot` matrices,
then exposes co-rotation, transformed wind, and total inertial atmosphere
velocity as typed values. Its synthetic-frame regression covers the rotation
sign convention, scalar/batch equality, empty batches, atomic validation, and
non-finite/overflow controls. `utopia_ng_atmosphere_driver_series` now adds a
separate versioned driver intake: its manifest fixes the payload hash, UTC
coverage, units, and record count, while the series provider interpolates
F10.7/Ap values without changing the drag or NRLMSIS interfaces. The committed
`drivers.regression.*` pair is marked `data_class=fixture` and requires an
explicit test-only opt-in; callers must select a separately acquired
production manifest for scientific runs. The intake parses its dedicated
manifest without touching the payload, then opens the sibling payload once,
retains that exact byte sequence through size/EOF and SHA-256 validation, and
parses strict ASCII from those same bytes before atomically publishing the
series. `drivers.regression.same_size_tampered.*` changes one numeric byte
without changing the 210-byte size and must fail at the SHA-256 boundary.

`utopia_ng_atmosphere_contract` now defines that provider's scalar request:
SOFA Fortran supplies UTC calendar fields, while UTOPIA retains SI/radian
geodetic inputs and converts only at the external-model boundary. It records
the leap-year day-of-year, seconds of day, local apparent solar time, previous
day and 81-day F10.7, and either daily Ap or an explicit six-slot AP(2:7)
history (the official seven-element vector includes daily AP(1) separately).
The contract regression is a deterministic synthetic vector; it does not
claim to be an NRLMSIS density result until the official NRL Fortran package
is hash-pinned and linked.

`atmosphere/hwm14-fixture/` exercises the independent HWM14 package intake
gate. Its manifest binds four explicit roles: official-ABI Fortran source,
HWM14 climatology coefficients, DWM disturbance coefficients, and
quasi-dipole coefficients. The payloads in this directory are plainly labelled
text markers, not model source or scientific coefficients, and the manifest is
`data_class=fixture`; the initializer rejects it without an explicit test-only
opt-in. For production, acquire the NRL HWM14 2014 distribution separately and
create a production manifest beside the canonical `hwm14.f90`,
`hwm123114.bin`, `dwm07b_104i.dat`, and `gd2qd.dat` payloads with their measured
byte sizes and SHA-256 values. Missing or partially bound packages do not
initialize a wind provider.

`utopia_ng_atmosphere_drag_workflow` is the typed composition point used by a
propagator: it consumes the SI mass density from the density contract and the
celestial atmosphere velocity from the SOFA kinematics adapter, then delegates
to the already-verified cannonball force law. Its regression compares the
workflow with direct drag evaluation and covers missing-provider and
non-finite-input rejection. The batch entry point carries `(species,n)` density
outputs and `(3,n)` velocities through the same kernel and verifies scalar/
batch acceleration identity plus atomic shape rejection.

`utopia_ng_nrlmsis21_provider` is the Fortran-only source adapter. It accepts
the SOFA-derived request contract, validates all nine species plus mass density
and temperatures in SI units, and exposes a serial batch path because the
official evaluator's reentrancy is not assumed. It deliberately returns
`status_missing_data` before an official NRL parameter set is selected;
`tools/fetch-nrlmsis21.ps1` accepts only the official NRL archive or the Wiley
Supporting Information S3 URL and records the selected source. The official
adapter's production initializer additionally reports the selected
`msis21.parm` path and measured SHA-256, and distinguishes missing, altered,
and upstream-initialization failures. A provider is exposed only after the
pinned digest and `MSISINIT` both succeed. That provider is explicitly bound
to upstream storm mode and its receipt records that mode. It requires all six
AP history slots and rejects missing history before `MSISCALC`; it never
fabricates history by copying daily AP. Daily mode remains unavailable until
it has an independent upstream instance/cache-reset boundary and an official
numerical oracle.

## WHU-CASM-UGM2025 static Earth gravity

`gravity/WHU-CASM-UGM2025_2159.degree10.gfc` is a complete triangular
degree-10 extraction (66 exact `gfc` rows) from the official
`WHU-CASM-UGM2025_2159` zero-tide field. The manifest fixes the model GM
`3.986004415e14 m3/s2`, reference radius `6378136.3 m`, fully-normalized
no-Condon--Shortley convention, actual upstream spherical maximum degree
2190, CC BY 4.0 license, and these identities:

- official zip SHA-256:
  `6D4D1DDEB08971C726E0CB3EE173A3BDD6604F00252D16A5FC5C8C3635F2CCED`;
- decompressed full GFC SHA-256:
  `9C86E4DA1E67330ECD20C459F760210FDB204A8227673A6B0FD3DE42B2D4A512`;
- committed degree-10 fixture SHA-256:
  `E66B648A7E5517A9AD1F3C1B58B958FF777097A239FAEAB8E44A01B3CC3C293F`.

The full field is external. Verify the package, payload, header, and every
fixture row with:

```powershell
.\tools\reference\verify-whu-casm-ugm2025.ps1 `
  -PackagePath C:\path\WHU-CASM-UGM2025_2159.zip
```

`baselines/whu-casm-ugm2025-degree10-gravity.txt` is an independent SciPy
potential/Cartesian-five-point oracle. The optional complete-field regression
uses `baselines/whu-casm-ugm2025-full-shtools.txt`, generated with hash-pinned
SHTOOLS 4.14.1 and `omega=0`. Set
`UTOPIA_NG_FULL_WHU_GRAVITY_MANIFEST` to a verified external WHU full manifest
to enable its 1500/2190-degree reader and vector checks.

## EGM2008 tide-free static Earth gravity

`gravity/EGM2008_TideFree.degree4.gfc` is a small, hash-pinned offline
conversion fixture.  It is not a claim that EGM2008 is installed at degree
2190.  The real upstream `EGM2008_to2190_TideFree` stream is external by
policy and is accepted only with its observed byte count `242534633` and
SHA-256
`7E448AAC4E1B8E63955890CBCA08286018ECC6D203E074A64BA5BDE21851438A`.

Create a production ICGEM payload and adjacent manifest without adding either
large file to Git:

```powershell
.\tools\install-egm2008-production.ps1 `
  -InputPath D:\orbits\EGM2008_Spherical_Harmonics\EGM2008_to2190_TideFree `
  -RetrievedUtc 2026-08-07T00:00:00Z
```

The default output is `extern\egm2008`, which is ignored by Git.  To enable
the optional complete-field reader/truncation regression, set:

```powershell
$env:UTOPIA_NG_FULL_EGM2008_MANIFEST = (Resolve-Path `
  .\extern\egm2008\EGM2008_TideFree.degree2190.manifest).Path
.\tools\fpm.ps1 test --target test_icgem_gravity_reader
```

This test proves loader identity, final degree/order access, and an explicit
`N=720, M=360` evaluation; it is intentionally not presented as an independent
full-degree external acceleration oracle.

Prefer the reproducible local gate when the external payload is installed:

```powershell
.\tools\verify-egm2008-production.ps1 `
  -ManifestPath .\extern\egm2008\EGM2008_TideFree.degree2190.manifest `
  -ShtoolsBaseline D:\orbits\utopia-external\gravity\egm2008\egm2008-shtools.baseline
```

The gate verifies the manifest/payload/header contract before setting the two
test-only environment variables and running the reader and gravity-evaluation
regressions. `-SkipFortranRegression` is only a metadata-contract inspection;
it does not validate a full coefficient triangle.

## AOD1B RL07 included in GOCO2025s

`gravity/AOD1B_RL07_included_in_GOCO2025s.gfc` is the official TU Graz
GOCO2025s companion term that must be subtracted before a matching RL07
AOD1B time series is added. It is a complete fully-normalized degree-180
temporal ICGEM profile with `gfct`, trend, annual, and semiannual records.
The manifest pins the release, UTC model-day convention, zero-tide profile,
CC BY 4.0 provenance, byte size, and SHA-256
`E4E087AA965EC95D5F42FBB94DBEE37CA9FC043D46E6F9BA6A373ECD089335F5`.
The source is the [TU Graz GOCO2025s repository](https://repository.tugraz.at/records/f48p8-8h651).
`utopia_ng_aod1b_included_gravity` validates the full triangular record
profile and exposes the coefficient-subtraction boundary; it does not claim
to be the three-hourly AOD1B time-series provider.

## AOD1B RL07 three-hourly ASCII fixture

`gravity/AOD1B_RL07_2020-01-01_X.degree4.asc` is a deterministic degree-4,
two-epoch extraction (00:00 and 03:00 UTC) containing all four official
products: ATM, OCN, GLO, and OBA. Its manifest records the upstream GFZ daily
file URI and compressed-source hash, while the fixture itself is pinned by
SHA-256
`9015EB5EB84D609775142B45CFDEF1F50F0400D90B77E48166A8307EE89DE068`.
Generate an equivalent fixture from any downloaded official ASCII file with:

```powershell
python .\tools\extract-aod1b-rl07-fixture.py `
  --input C:\path\AOD1B_YYYY-MM-DD_X_07.asc `
  --output .\data\gravity\AOD1B_RL07_YYYY-MM-DD_X.degree4.asc `
  --maximum-degree 4 --epochs 2
```

The Fortran reader also accepts complete degree-180 daily files through an
external path. `GLO` is the normal precise-orbit-determination combination;
the provider keeps ATM/OCN/OBA separate and uses the file's own GM and radius.

Manifest-backed intake parses the manifest first, pins the GFZ provider,
RL07 model/release, official source-URI family, local and upstream SHA-256
anchors, UTC validity interval, and product role, then opens the sibling ASCII
payload exactly once as a stream. Size, EOF, SHA-256, strict-ASCII validation,
header/coefficient parsing, epoch coverage, and ATM/OCN/GLO/OBA ordering all
consume those same retained bytes. Any failure publishes an empty model. The
degree-0 boundary fixtures include a byte-count-preserving product tamper with
both stale- and matching-digest manifests so hash and semantic rejection are
tested independently; they are diagnostic fixtures, not scientific fields.

The composition provider `utopia_ng_goco_aod1b_rl07_gravity` makes the
normalization boundary explicit. For a selected RL07 product it forms
`GOCO2025s + AOD1B_RL07 - AOD1B_RL07_included_in_GOCO2025s`; each source term
is mapped to the GOCO target with its GM ratio and degree-dependent reference
radius ratio before summation. The perturbing API starts at degree 2, while the
full evaluator retains the source degree-zero/degree-one terms for callers
that need them.

## FES2014b ocean-tide POT fixture

`gravity/FES2014b_without_S1.degree4.POT.txt` is a deterministic degree/order-4
subset of the official SEDOO/GRACE FES2014b spherical-harmonic POT export. It
retains all 35 constituents and 498 sparse coefficient records, with source
tokens preserved and amplitudes in the upstream `10^-11` normalized-coefficient
unit. The manifest pins the upstream SHA-256
`1062F60973F7FEB56236F06DF4D076C33FD911FD82925CDB259857AF37F75C78`, the
fixture SHA-256
`0B0A9C4D05141BFF4E99AD5966AC0807AAED718B69C8F4CDB621927B3E9F8E9A`, and the
zero-tide, Earth-fixed, fully-normalized convention.

The Fortran provider synthesizes the coefficients with the SOFA-backed Delaunay
arguments and IERS 2010 equation 6.15. It is intentionally a separate provider
from GOT5.6: FES POT records carry prograde/retrograde `C+/S+/C-/S-` amplitudes,
not GOT5.6's compact linear TT phase. The degree-1 terms are cleared for the
center-of-mass force boundary. The official degree-100 field and native FES
grid/NetCDF conversion remain external follow-up inputs; this committed file is
the reproducible parser/evaluator baseline.

## FES ocean-tide grid interchange fixture

`loading/fes2014b_m2_grid.regression.txt` is a synthetic, hash-pinned M2
complex sea-surface-elevation grid used to exercise the FES grid boundary. The
portable format retains east-positive cell-centre coordinates, a wet/land mask,
and real plus imaginary elevation in metres. It is deliberately not BLQ and not
a geopotential file. Production FES2014b/FES2022 NetCDF conversion must create
a manifest recording the original archive SHA-256, model/release, licence, mask
policy, and exact converter invocation; only a declared Green-function
convolution may derive station loading or harmonics.

The text-grid loader retains one exact byte snapshot, checks manifest size,
stream EOF, and SHA-256 on those same bytes, then parses strict ASCII into a
private candidate before publication. The matching `same_size_tampered`
fixture changes one numeric byte without changing the 389-byte length and must
fail at the SHA-256 boundary with no partially published grid.

The `fes2014b_*_loading_kernel.*` fixtures exercise the separate
`utopia-fes-loading-green-kernel` boundary. Each row is a real, pre-integrated
ITRS/CE Cartesian response in metres of station displacement per metre of
complex sea-surface elevation. These files are synthetic quadrature fixtures,
not an Earth-loading Green function or a BLQ product; production conversion
must pin the physical loading model, coastline treatment, geocentre convention,
and licensed FES source independently.

## IERS leap seconds

`time/Leap_Second.dat` is a normalized, offline copy of the IERS
`Leap_Second.dat` product current through Bulletin C 72 (2026-07-06). The
source declares an expiry of 2027-06-28, represented by the manifest as the
exclusive endpoint MJD 61584. UTC operations at or beyond that boundary fail
closed until a newly validated product is installed.

- official source:
  `https://hpiers.obspm.fr/eoppc/bul/bulc/Leap_Second.dat`;
- exact downloaded upstream SHA-256:
  `6CB6F5D4B819F2E568E25DB4B0B26D89DEDF031FDFFB18BC94D40F4E94E268D7`;
- normalized fixture SHA-256:
  `14A13ABB5ACE6709F0C8C8273DABA87C308D949D09F1C88FE48DD797F9E8D14E`.

Normalization removes insignificant trailing blanks only, so the upstream and
fixture hashes are intentionally distinct. The loader verifies the normalized
fixture bytes, requires integral effective MJDs and offsets, requires every
post-1972 transition to change TAI-UTC by exactly one second, and retains both
hashes in provenance. The provider must be explicitly initialized once before
any UTC, EOP, or frame operation; it is immutable afterwards.

## IERS EOP 20u24 C04

`iers/eopc04_20u24_2016_leap.txt` contains four consecutive 0h UTC records
around the 2016-12-31 leap second. The records were extracted without changing
their numeric fields from:

- product: EOP 20u24 C04, IAU 2006/2000A dX/dY edition;
- realization: ITRF2020-u2024;
- release publication date: 2026-07-23;
- official source:
  `https://datacenter.iers.org/products/eop/long-term/c04_20u24/eopc04_20u24.1962-now`;
- downloaded full-file SHA-256:
  `A2C26ADE6B1A5A8F899D36BDB397015D61576DF7BE1E517F0501DC971D26ACA4`;
- fixture SHA-256:
  `E97CF638863F59FA804F7EF3078A3E518DFACB10E6578ECA0921675C4BF70FDA`.

The loader verifies the fixture's raw byte size and SHA-256 before parsing. It
converts angular fields from arcseconds to radians, preserves seconds for
UT1-UTC and LOD, retains formal errors and pole rates, marks the records final,
and obtains TAI-UTC from the explicitly initialized, manifest-validated
Fortran `iau_DAT` provider.

EOP manifest schema v2 declares correction state per physical family:
`ocean_tide_eop_state`, `polar_libration_eop_state`,
`axial_libration_eop_state`, and `zonal_tide_eop_state`. The C04 and
finals2000A fixtures declare the ocean and libration families `removed`, so
the corrected-EOP service restores them after interpolation. They declare the
long-period zonal family `included`; the service removes its linearly
interpolated node contribution and restores the model at the query epoch.
This regularization prevents both double correction and interpolation loss.

The fixture state assignment was reviewed on 2026-07-26 against the following
IERS material and is part of the data contract, not a runtime guess:

| Correction family | C04/finals state | External basis |
| --- | --- | --- |
| Diurnal/semidiurnal ocean-tide EOP | `removed` | IERS Conventions updated Chapter 5, Section 5.5: the distributed polar-motion, UT1, and LOD values omit these subdaily terms and require restoration after interpolation. |
| Polar-motion libration (`PMSDNUT2`) | `removed` | IERS Conventions updated Chapter 5, Section 5.5.1: the quasi-diurnal libration terms are treated like the omitted ocean-tide variations. |
| Axial libration (`UTLIBR`) | `removed` | IERS Conventions updated Chapter 5, Section 5.5.3.1: the subdaily UT1/LOD libration terms are not part of distributed values. |
| Zonal tide (`RG_ZONT2`) | `included` | The IERS C04 product guide states that UT1 and LOD are subject to the 5.64-day-to-18.6-year zonal solid-Earth-tide variations. |

Pinned evidence:

- updated IERS Conventions Chapter 5:
  `https://iers-conventions.obspm.fr/content/chapter5/icc5.pdf`;
- IERS C04 product guide:
  `https://hpiers.obspm.fr/eoppc/eop/eopc04_05/C04.guide.pdf`;
- EOP 20u24 release metadata used by this fixture:
  `https://datacenter.iers.org/versionMetadata.php?filename=latestVersionMeta%2F254_EOP_C04_20u24.62-NOW254.txt`.

Any future product whose processing differs must ship a new manifest with
independently reviewed family states; copying these values by product name is
not permitted.

`*_bad_hash.manifest` is an intentionally invalid negative-test input.
`eopc04_20u24_extra_field.*` is a generated negative fixture and is not an
upstream extract.

## IERS finals2000A

The two `finals2000A_*` fixtures retain the official fixed-column layout and
exercise the component-specific Bulletin A `I`/`P` flags, the
observed-to-predicted transition, missing LOD, and missing dX/dY. They were
extracted from:

- product: `finals2000A.all`, Bulletin A fields only;
- official source:
  `https://datacenter.iers.org/products/eop/rapid/standard/finals2000A.all`;
- retrieved full-file SHA-256:
  `F707EA5031A467F1A3B2F0645FAC2F627095ED0CB41D34C515B495CB81A5A25D`;
- observed/predicted fixture SHA-256:
  `F9F91358610057AAF1AC92D17B1125B6B26276344D65DF526E09FAF859DFB49C`;
- missing-CIP fixture SHA-256:
  `821F10938CBD03532D5930A2B88A6A188BF8D89A010EB2D6BFDFFDBB591E6473`.

The parser uses the published column positions. It never mixes Bulletin A and
Bulletin B fields, never turns a blank into a physical zero, and requires an
explicit policy before accepting predicted or incomplete records.
`finals2000A_invalid_cip_flag.*` is a generated negative fixture and is not an
upstream extract.

## ITRF2020-u2024 station coordinates and discontinuities

The `ITRF2020-u2024-ILRS-TRF.fixture.SSC` and
`ITRF2020-u2024-soln-slr.fixture.snx` fixtures provide a small, reproducible
station-coordinate/velocity and discontinuity pair for the ITRF SSC reader.
Each manifest pins the ITRF2020-u2024 provider, release, source URI, exact
payload size, SHA-256, epoch convention, and extracted station rows. The two
payloads are retained as separate immutable byte streams; each is checked for
exact size/EOF and SHA-256 before strict SINEX parsing. The discontinuity
same-size tamper fixture is rejected before any station estimate or segment is
published, and a failed pair load clears the complete catalog atomically.

## Reproducing the upstream extraction

The committed fixture hashes prove the exact local bytes. To additionally
prove that the positive fixture rows match the pinned full IERS products,
retain those two downloaded files and run:

```powershell
.\tools\verify-eop-upstream.ps1 `
  -C04Path C:\path\to\eopc04_20u24.1962-now `
  -Finals2000APath C:\path\to\finals2000A.all
```

The verifier first checks each full upstream SHA-256, selects the declared MJD
rows, restricts finals2000A to Bulletin A columns 1--134, and then performs
line comparisons after removing insignificant trailing blanks from fixed-width
Bulletin A records. The ordinary offline test suite does not claim upstream
verification when those full products are absent.

## ITRF2020 plate-motion model

`itrf/ITRF2020-PMM.dat` is the normalized LF extraction of the ITRF2020
horizontal plate-motion model. Its manifest pins the ITRF provider, release,
official URI, local payload SHA-256, upstream digest, units, and the explicit
policy that vertical motion is not supplied. The PMM loader retains one stream
snapshot, checks its exact size and SHA-256, and parses that same byte array;
the same-size tampered fixture is rejected before any plate coefficient is
published.

## ITRF2020-u2024 GNSS post-seismic deformation

`itrf/ITRF2020-u2024-psd-gnss.fixture.snx` retains exact SITE/ID and
SOLUTION/ESTIMATE records for AB01 and TSKB from the official GNSS PSD
catalog. The fixture intentionally covers two different earthquakes for one
component and two logarithmic terms for the same station, component, and
earthquake. Its manifest pins:

- data set: ITRF2020-u2024, release 2025-09-25;
- official source:
  `https://itrf.ign.fr/ftp/pub/itrf/itrf2020-u2024/ITRF2020-u2024-psd-gnss.snx`;
- full-file SHA-256:
  `DB14036CC61E6EEC97E86E4D69AA0222A80A28E2F38D9A2955C0BF7F30949B10`;
- time convention: SINEX UTC, with elapsed Julian years equal to
  `(MJD_UTC-MJD_eq_UTC)/365.25`;
- units: amplitude metres and relaxation-time Julian years;
- frame: local ENU parameters associated with ITRF2020-u2024.

The provider strictly pairs adjacent amplitude and relaxation records,
cross-checks the selected station DOMES identifier, accumulates all elapsed
events, and gates every term to exactly zero at and before its earthquake.
Local ENU displacement and analytic instantaneous velocity are transformed
with a SOFA Fortran GRS80 frame derived from the propagated station vector.
Formal standard deviations are retained, but this baseline does not claim
full SINEX covariance propagation. The loader retains one immutable SINEX byte
stream, checks exact size/EOF and SHA-256 before parsing, and publishes the
catalog only after the complete candidate is valid; the same-size tampered
fixture is rejected before any site or term is visible.

Verify the extracted records against a downloaded complete catalog:

```powershell
.\tools\reference\verify-itrf2020-u2024-psd.ps1 `
  -GnssSinexPath C:\path\ITRF2020-u2024-psd-gnss.snx
```

`baselines/itrf2020-u2024-psd-parametric.txt` is an independent local-ENU
oracle generated by compiling the official ITRF2020 `parametric.f`, whose
SHA-256 is
`E3817D992F3120FF420563151A87B7705377B3FFAEBCBC6E9EAE8615CF4DBDA3`.
Reproduce it with:

```powershell
.\tools\reference\generate-postseismic-oracle.ps1 `
  -OfficialParametricSource C:\path\parametric.f -Check
```

The official ITRF2020-u2024 data-set citation is
`https://doi.org/10.18715/IPGP.2025.MH0MIN1J`.

## IERS solid Earth tide oracle

`baselines/iers2010_solid_earth_tide_f77.txt` pins the official DEHANTTIDEINEL
Fortran 77 displacement rows used by the scalar and `(3,n)` batch production
interfaces. The batch API reuses these same UTC epochs and explicit ITRS
station/Sun/Moon vectors; it adds no hidden ephemeris or frame data and must
preserve the scalar component fields column by column.

## SOFA Fortran frame-rate oracle

`baselines/gcrs_itrs_rdot_sofa_f_2017.txt` pins a GCRS-to-ITRS rotation-rate
matrix at 2017-01-01 12:00:00 UTC. It is generated entirely with the vendored
official SOFA 2023-10-11 Fortran 77 implementation and the verified C04
fixture. The standalone generator does not call the production frame service:
at five real SI epochs it independently repeats UTC/TAI/TT/UT1 conversion,
family-aware EOP correction, and the complete CIO rotation chain, then applies
a fourth-order five-point derivative. The artifact retains the unprojected
derivative and its rotation-group constraint residual.

The production implementation instead uses a two-point, 0.1-second local
derivative with explicit LOD and EOP rates, followed by tangent-space
projection. No C binding, ERFA, PyERFA, or Python participates in either path.
Regenerate to a chosen path, or verify the committed baseline, with:

```powershell
.\tools\generate-frame-oracle.ps1 `
  -OutputPath .\build\frame-oracle-sofa-f.txt
.\tools\generate-frame-oracle.ps1 -Check
```

## IERS solid Earth pole-tide oracle

`baselines/iers2010_solid_earth_pole_tide.txt` pins three synthetic geometries
that isolate the secular-pole epoch, arcsecond/milliarcsecond conversion, the
negative sign in `m2`, and the south/east/up-to-ITRS transformation. The
standalone Fortran generator under `tools/reference` implements Chapter 7
equations (21), (25), and (26)-(28) directly and does not import a production
UTOPIA module.

## IERS HARDISP ocean-loading oracle

`baselines/iers2010_hardisp_v1_3_0_onsala.txt` is the 24-hour Onsala test
published in the packaged IERS Conventions v1.3.0 `HARDISP.F`. It fixes the
official UTC start, one-hour sampling, BLQ coefficients, and output order
`dU,dS,dW`. The oracle harness changes only the program name and output format
to expose the reference program's single-precision results without
six-decimal rounding. The production test
explicitly rearranges this to BLQ U/W/S and then verifies the U/N/E signs.
The exact six-line coefficient payload is committed as
`baselines/iers2010_hardisp_v1_3_0_onsala.blq` with SHA-256
`DC64EC3E1F3A33C0649C1C28C38F3074272AF8B4F27B6A225156018580A53289`;
the oracle verifier checks this hash before passing the bytes to HARDISP.

The baseline can be reproduced without importing any production UTOPIA module:

```powershell
.\tools\reference\verify-hardisp-v1.3.0.ps1 `
  -PackagePath C:\path\to\iersconventions_v1_3_0.tar.gz
```

The script rejects an archive or internal source with a different SHA-256,
compiles the original fixed-form program with GFortran, feeds the official
Onsala BLQ record through standard input, and compares all 24 high-precision
output rows. The temporary derived main program is renamed and differs from
upstream only by replacing `3F14.6` with `3ES26.17`; all numerical support
routines remain the hash-verified packaged sources.
The committed coefficient fixture is historical oracle evidence only; it is
not a silent production default or a claim that CSR4.0 is a current ocean
model.

The production module also provides a batch entry point for `(3,n)` station
vectors, UTC epochs, and per-station BLQ records. It preserves the scalar
U/W/S, U/N/E, ITRS, harmonic-count, and CE/CM metadata fields, while rejecting
shape or provider failures atomically.

`loading/blq_regression.ce.manifest` and its payload exercise the production
file boundary for station-specific BLQ coefficients. The manifest binds the
payload SHA-256, station extraction policy, GRS80 geodetic coordinates, UTC
epoch convention, U/W/S principal-11 positive phase lag, and CE/no-CM
correction semantics. `load_ocean_tidal_loading_coefficients` rejects an
anonymous BLQ fragment, a CE/CM mismatch, an incomplete manifest, or trailing
records before the coefficients can enter the HARDISP evaluator. Manifest
preflight is followed by exactly one stream open; size, EOF, SHA-256,
strict-ASCII checks, and all BLQ records consume the same retained bytes. A
same-size fixture changes only `TEST/A` to `TEST/B` while keeping 547 bytes and
the original manifest digest, proving that byte-count preservation cannot
bypass the trust boundary. Failed intake publishes an empty coefficient
record. The checked-in payload is synthetic and intentionally opt-in; it is
not production station data. Real station BLQ files must be extracted and
licensed separately.

## IERS ocean pole-tide loading

`iers/opoleloadcoefcmcor_v1_3_0_fixture.txt` is an attributed 3 by 3
longitude/latitude slice of the Desai (2002) ocean pole-load deformation grid
distributed with the IERS Conventions Chapter 7 additional information. It
exists only for offline parser, interpolation, and official-oracle tests; the
24 MB decompressed 720 by 360 production grid is deliberately external.

The manifest pins all three upstream identities:

- official compressed grid SHA-256:
  `3F256265439AE9C9081107950B4BE76FF649D71C1F946EDDEDBA55728AE60234`;
- complete decompressed grid SHA-256:
  `3B1D099DF46AF0C4A7B5D3FD58DB609E1B59579FC4329D29F1150B8CF1375E64`;
- IERS Conventions v1.3.0 package SHA-256:
  `5F6215B74D22CF53C5F8C40804DB091F5EA2CAFDAA5E131B8A9CA87C0FB43EA1`.

The grid contract fixes dimensionless real/imaginary radial-north-east
coefficients, spherical geocentric latitude, east-positive longitude, and the
published CM/CMC=true frame. The parser accepts either the committed official
3 by 3 extraction policy or an external complete official 720 by 360 policy;
both retain one immutable payload byte stream, verify its exact size and
SHA-256 before strict-ASCII parsing, and require strict row order. The
same-size tampered fixture is expected to fail at that hash boundary; no
path-based reopen is used after the bytes are retained.

`baselines/iers2010_ocean_pole_tide_v1_3_0_subset.txt` retains three rows from
the official `opoleloadcmcor.test`. The upstream file uses the withdrawn IERS
2003 mean pole and explicitly labels it “only as a test,” so the baseline feeds
its already-computed `m1,m2` values only into the low-level equation oracle.
The production entry point always derives wobble from corrected EOP and the
2018 secular pole.

Reproduce both committed subsets from the frozen official package without
calling a production UTOPIA model:

```powershell
.\tools\reference\verify-ocean-pole-v1.3.0.ps1 `
  -PackagePath C:\path\to\iersconventions_v1_3_0.tar.gz
```

## NASA IMLS non-tidal atmospheric loading

The two `loading/atm_merra2_20260701_*_wettzell.eph` fixtures retain the exact
WETTZELL `S` and `D` records from adjacent NASA International Mass Loading
Service `ATM_MERRA2` total-mass snapshots. Only the EPHEDISP structural counts
and surrounding description were reduced to form one-site offline fixtures.
The full 4341-site source files are external and are identified by:

- `atm_merra2_20260701_1200.eph`, SHA-256
  `3299841F2A6E2C0C5BD7E59C11920AB260CA3F4D9C753F1ED6E5699557343AF3`;
- `atm_merra2_20260701_1800.eph`, SHA-256
  `6293E980544A03BB209EA2DB38A5053F1C6DBCDDBE9B449C471C893592D0B07C`.

The fixtures have SHA-256 values
`035862F9A5E6C67F5B39A677C501964100EE0A23EE42532609B89F189EF46D9A`
and
`736A7B9C21D7CA48E53980D15E317D89D5A4891D18D0BF331F1EAC12D6097ABE`,
respectively. Their manifests additionally fix:

- provider/model: NASA IMLS `ATM_MERRA2`, generated by MALO 2.11;
- signal: non-tidal atmospheric loading with diurnal and semidiurnal
  atmospheric-tide bands removed;
- origin and basis: CM, geocentric Up/East/North, metres;
- elastic Earth model: STW105;
- validity radius: the EPHEDISP `A` record, used with coordinate-based rather
  than station-name matching.

EPHEDISP 2005.06.30 normatively defines the `T begin` epoch as integer MJD
midnight plus seconds in **TAI**. The loader therefore ignores the
informational calendar field, constructs a two-part TAI Julian date, and uses
the existing SOFA Fortran UTC-to-TAI conversion before interpolation. In July
2026 the fixture's `12:00:00 TAI` boundary corresponds to `11:59:23 UTC`.

The service permits linear interpolation only across an adjacent native
six-hour pair and fails outside that interval. It transforms the provider's
geocentric U/E/N displacement to ITRS using the matched EPHEDISP `S`-record
basis and rejects composition with CE loading. The provider does not state an
explicit dataset license on the accessed product pages, so full products are
not redistributed; the manifest records that limitation instead of inferring
an SPDX license.

## IERS RP03 S1/S2 atmospheric-tide coefficient intake

`loading/rp03_site_coefficients.regression.*` defines the strict intake shape
for a preconvolved RP03 site solution.  It is an intentionally synthetic,
opt-in regression fixture and is not a physical loading product.  The loader
retains the coefficient payload with one stream read, checks its declared size
and SHA-256 over that byte image, and parses the same bytes as strict ASCII; it
does not reopen a verified pathname.  No exact official RP03 site-product
provider/model/release/URI/payload anchor has been audited, so a caller-authored
`data_class=production` manifest always fails closed.  Each fixture site record
supplies its exact ITRS coordinate and the U/E/N `A1,B1,A2,B2` metre
coefficients used by TN36 equation (7.19).  The provider never interpolates one
site solution to a different station coordinate.

The [IERS Conventions (2010), Section 7.1.3](https://iers-conventions.obspm.fr/conventions/content/tn36.pdf)
recommends Ray and Ponte (2003) RP03 and specifies S1/S2 phase in UT1.  The
module also implements TN36 table 7.6's published CM translation directly, but
exposes it separately from the site displacement.  It must not be substituted
for the CE/CM station grid or added to non-tidal `ATM_MERRA2` snapshots unless
the latter explicitly declare the diurnal and semidiurnal bands removed.

After downloading the two complete snapshots, verify both upstream hashes and
prove that every retained `A`, `T`, WETTZELL `S`, and WETTZELL `D` record is
byte-for-byte identical:

```powershell
.\tools\reference\verify-imls-atmospheric-loading.ps1 `
  -LeftSnapshotPath C:\path\to\atm_merra2_20260701_1200.eph `
  -RightSnapshotPath C:\path\to\atm_merra2_20260701_1800.eph
```
