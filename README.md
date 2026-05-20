# final-project-Krishnakantparida

VBS simulation using SMEFT for the PHY505 term paper project.

## Workspace Layout

- `MC_NanoAODv15.tar.xz.part-00`
- `MC_NanoAODv15.tar.xz.part-01`
- `analysis/run_wzjj_analysis.py`
- `scripts/activate_project.sh`
- `requirements.txt`

## Restoring The ROOT Inputs

The NanoAOD folder is stored in split tarball form so it can be kept in GitHub without exceeding the per-file upload limit.

Rebuild the archive and extract it with:

```bash
cat MC_NanoAODv15.tar.xz.part-00 MC_NanoAODv15.tar.xz.part-01 > MC_NanoAODv15.tar.xz
tar -xJf MC_NanoAODv15.tar.xz
```

This recreates:

- `MC_NanoAODv15/wpzjjdim6_ewk/Run3Summer24NanoAODv15_merged.root`
- `MC_NanoAODv15/wmzjjdim6_ewk/Run3Summer24NanoAODv15_merged.root`
- `MC_NanoAODv15/*/events_structure.txt`

## Local Environment

The project uses a local Python virtual environment named `.projenv` and the ROOT installation already available on this machine.

Create and populate the environment:

```bash
python3 -m venv .projenv
.projenv/bin/pip install --upgrade pip setuptools wheel
.projenv/bin/pip install -r requirements.txt
```

Activate the project environment with ROOT paths:

```bash
source scripts/activate_project.sh
```

This helper exposes the ROOT command-line tools from the local installation while keeping the Python analysis stack inside `.projenv`. The plotting and NanoAOD analysis script uses `uproot` for stable local reproducibility.

Check the ROOT version on this machine:

```bash
root-config --version
```

Current detected ROOT version:

```text
6.39.01
```

## Analysis Workflow

Run the event selection and plot production with:

```bash
source scripts/activate_project.sh
python analysis/run_wzjj_analysis.py
```

This script:

- reads the merged NanoAOD files for `wpzjjdim6_ewk` and `wmzjjdim6_ewk`
- builds electron and muon candidates from NanoAOD branches
- reconstructs a Z candidate from the best opposite-sign same-flavor lepton pair
- reconstructs the W candidate from the remaining lepton plus missing transverse momentum
- selects VBS-like events using:
  - `MET > 30 GeV`
  - `mjj > 500 GeV`
  - `mll > 20 GeV`
  - `pT(l1) > 25 GeV`
  - `pT(l2) > 20 GeV`
  - `pT(j) > 30 GeV`
  - `Δηjj > 2.5`
  - `|ηj| < 5`
  - `|ηl| < 2.5`
- writes selected-event tables to `outputs/tables/`
- writes summary information to `outputs/selection_summary.csv`
- makes CMS-style plots in `outputs/plots/` with linear y-axis scales and the following fixed binning:
- `m_jj`: `100 GeV` per bin
- `MET`: `20 GeV` per bin
- `m_WZ`: `100 GeV` bins for `0-500 GeV`, `250 GeV` bins for `500-1000 GeV`, and `500 GeV` bins above `1000 GeV`
- `m_ee`: `5 GeV` per bin

## Current EFT Reweight Status

The current merged ROOT files contain the branch `LHEReweightingWeight`, but the sampled events inspected from these files have empty reweight arrays. Because of that, the requested benchmark overlays:

- `Quad cHq3`, `Lin cHq3`, `SM + EFT cHq3 = 0.01, 0.1, 1.0`
- `Quad cW`, `Lin cW`, `SM + EFT cW = 0.01, 0.1, 1.0`
- `Quad cHWB`, `Lin cHWB`, `SM + EFT cHWB = 0.01, 0.1, 1.0`
- `Quad cHl1`, `Lin cHl1`, `SM + EFT cHl1 = 0.01, 0.1, 1.0`

cannot be reconstructed honestly from these two merged files alone.

The script still produces the full event-selection workflow and SM baseline histograms for:

- `m_jj`
- `MET`
- `m_WZ`
- `m_ee`

To finish the EFT overlay plots, one of the following is needed:

1. event-level EFT reweight arrays populated in the NanoAOD
2. a map from reweight indices to Wilson-coefficient benchmarks
3. separate ROOT files already generated for the required `Lin`, `Quad`, and `SM + EFT` benchmark points

When those inputs are available, the plotting script can be extended directly on top of the current selection pipeline.
