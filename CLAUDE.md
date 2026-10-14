# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

WRemnants is the CMS electroweak precision measurements analysis framework for W/Z boson mass measurements, strong coupling constraints, cross-section measurements, and related generator-level studies. It handles the full analysis chain: NanoAOD event processing → histograms → fit input preparation. Statistical inference is performed by the companion [rabbit](https://github.com/WMass/rabbit) framework (a submodule here — see `rabbit/CLAUDE.md` for its own documentation).

## Environment Setup

This code runs inside a Singularity/Apptainer container. If Claude Code is launched from within the container, it inherits the container environment and can execute analysis commands directly.

```bash
# Start the container (adapt APPTAINER_BIND to your cluster)
export APPTAINER_BIND="/tmp,/run,/cvmfs/etc/grid-security,/home/,/work/,/data"
singularity run /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling\:latest
# Add --nv flag for NVIDIA GPU support (e.g. for fitting)

# One-time: enable git LFS
git lfs install

# One-time: activate pre-commit hooks
git config --local include.path ../.gitconfig

# Each session: source setup (sets WREM_BASE, PYTHONPATH, submodule env vars)
source setup.sh
```

## Submodules

| Submodule | Repo | Role |
|---|---|---|
| `narf/` | github.com/bendavid/narf | RDF computational backend for histogram production |
| `wums/` | github.com/WMass/wums | Pure Python utilities: I/O, plotting, histogram manipulation |
| `rabbit/` | github.com/WMass/rabbit | TensorFlow 2 + SciPy fitting framework (has its own CLAUDE.md) |
| `wremnants-data/` | gitlab.cern.ch/cms-wmass/wremnants-data | Resource files: data quality JSONs, scale factors, theory corrections (uses Git LFS on CERN GitLab). Occasionally modified when new inputs arrive from external frameworks. |

## Repository Structure

```
scripts/
  histmakers/       # Histogram production from NanoAOD (main entry points)
  rabbit/           # Fit input preparation (setupRabbit.py is the main script)
  plotting/         # Data visualization
  corrections/      # Compute correction files
  ci/               # CI scripts (run_with_singularity.sh, setup_and_run_python.sh)
  tests/            # Statistical tests
  recoil/           # Hadronic recoil calibration studies
wremnants/
  production/       # Histogram production classes using RDF
    datasets/       # Dataset definitions (datasetDict_*.py)
    systematics.py  # Systematic variation definitions
  postprocessing/   # Histogram analysis & fit input preparation
    datagroups/     # DataGroups classes for grouping processes
    histselections.py
    rabbit_helpers.py
  utilities/        # Shared utilities
    parsing.py      # Common CLI argument definitions
    binning.py      # Binning utilities
narf/               # Submodule
wums/               # Submodule
rabbit/             # Submodule (see rabbit/CLAUDE.md)
wremnants-data/     # Submodule (Git LFS)
notebooks/          # Jupyter notebooks for exploration
```

## Typical Analysis Workflow

### 1. Histogram production

```bash
# W mass analysis
python scripts/histmakers/mw_with_mu_eta_pt.py -o outputFolder/

# Similar scripts for other analyses:
# mz_wlike_with_mu_eta_pt.py, mz_dilepton.py, etc.
```

### 2. Postprocessing / plotting

```bash
# Data/MC stack plots
python scripts/plotting/makeDataMCStackPlot.py ...
```

### 3. Fit input preparation

```bash
python scripts/rabbit/setupRabbit.py \
  -i outputFolder/mw_with_mu_eta_pt_scetlib_dyturboCorr.hdf5 \
  -o outputFolder/
# Output: subfolder like WMass_pt_eta/ (name encodes analysis options)
```

### 4. Fitting

Performed in the rabbit framework. See `rabbit/CLAUDE.md`.

## Key Files

> This list is preliminary and based on initial code exploration rather than experience working with the codebase. It should be updated over time as more is learned about which files are actually most relevant.

- `wremnants/utilities/parsing.py` — shared CLI argument definitions used across many scripts
- `wremnants/utilities/binning.py` — binning utilities
- `wremnants/production/systematics.py` — systematic variation definitions
- `wremnants/production/datasets/datasetDict_*.py` — dataset definitions per era/stream
- `wremnants/postprocessing/datagroups/datagroups.py` — process grouping for postprocessing
- `wremnants/postprocessing/rabbit_helpers.py` — fit input construction helpers
- `scripts/histmakers/histmaker_template.py` — skeleton for new histmakers
- `scripts/inspect/print_command.py` — inspect the command and metadata (git hash, diff, timestamp) stored inside an output file (HDF5 or ROOT) produced by this framework or rabbit

## File Formats

- **Event input**: CMS NanoAOD `.root` files (read-only, processed by histmakers via narf/RDF)
- **Histograms**: HDF5 (output of histmakers)
- **Fit inputs**: HDF5 tensor (produced by scripts in `scripts/rabbit/`, e.g. `setupRabbit.py`)
- **Fit results**: HDF5 (output of rabbit)

ROOT files also appear for some corrections but are not a primary format in the analysis chain.

## Code Style Guidelines

- **Functions**: `snake_case`
- **Classes**: `CamelCase` (capital first letter)
- **CLI arguments**: `camelCase`, avoid the `dest` keyword
- Modular approach — avoid cross-dependencies between functions and classes
- Don't pass raw `args` objects across functions
- Avoid "magic strings" to activate specific logic
- PRs should target one subject at a time

## Linting

Pre-commit hooks run `isort` and `black` (line length 88) on staged files, then abort if files were modified (requiring re-staging). Submodules (narf, rabbit, wums, wremnants-data) are excluded from linting.

## CI

GitHub Actions (`.github/workflows/main.yml`) runs on PRs and on a schedule (Tue/Thu/Sat at 01:00 UTC, weekdays at 05:30 UTC). Checks: isort, flake8, black, syntax validation, histogram production, and fit validation on test data.

This file also implements full analysis chains and is a useful reference for how analyses are run. Note that some command-line options are chosen for code coverage rather than reflecting the exact recipe for a production run.

## Theory Agnostic Analysis

```bash
# Histogram production
python scripts/histmakers/mw_with_mu_eta_pt.py -o outputFolder/ \
  --theoryAgnostic --noAuxiliaryHistograms

# Fit input preparation
python scripts/rabbit/setupRabbit.py \
  -i outputFolder/mw_with_mu_eta_pt_scetlib_dyturboCorr.hdf5 \
  -o outputFolder/ --absolutePathInCard --theoryAgnostic

```

## Reproducibility

Every plotting script stores a `.log` file alongside the output, recording the exact command, git hash, and local git diff used to produce the plot. This makes every plot fully reproducible from the initial data.

To inspect the provenance of any output file (HDF5 or ROOT) produced by this framework or rabbit:

```bash
python scripts/inspect/print_command.py file.hdf5          # print the command
python scripts/inspect/print_command.py file.hdf5 --hash   # also print git hash
python scripts/inspect/print_command.py file.hdf5 --diff   # also print git diff
python scripts/inspect/print_command.py file.hdf5 --all    # print all metadata
```

## Notes

- Each script has many options; common ones are defined in `wremnants/utilities/parsing.py`. Check `--help` and the script source for analysis-specific options.
- `scripts/analysisTools/` contains contributor-specific scripts and should not be relied upon as part of the shared framework.
- **Histmakers can take a very long time** — up to a couple of hours. The single-lepton W mass histmaker (`mw_with_mu_eta_pt.py`) is slower than the dilepton Z mass one (`mz_dilepton.py`). A progress bar is shown during the run. Do not assume the job is stuck and abort it.
