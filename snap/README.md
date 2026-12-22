# Building & Installing the Apsis Snap (Linux)

## Build on Ubuntu / Linux

```bash
sudo snap install snapcraft --classic
git clone https://github.com/bubufatty/apsis.git
cd apsis
snapcraft
```

This builds `apsis_0.3.0_<arch>.snap` containing:
- The compiled Fortran engine (`apsis`, built with `--portable` for cross-CPU compatibility)
- Isolated Python environment with all dependencies from `requirements.txt` (`numpy`, `scipy`, `matplotlib`, `astropy`, `pyerfa`, `sgp4`)
- Orchestration CLI (`apsis.run`), local Web GUI (`apsis.gui`), and the WE0913A reproducibility example (`apsis.verify-we0913a`)

## Install & Run Locally

```bash
sudo snap install apsis_0.3.0_*.snap --dangerous

# Run WE0913A reproducibility verification (no external data required)
apsis.verify-we0913a

# Launch local Web GUI
apsis.gui

# Run CLI jobs with your external ephemeris/gravity directory
export APSIS_DATA_ROOT=/path/to/apsis-data
apsis.run job.json --output ~/apsis_runs/run01
```
