# ARLab v1.0 — Autonomous Research Laboratory

A local, human-supervised research prototype integrating molecular docking, molecular dynamics, reviewed biological literature, historical observation replay and a live 3D virtual laboratory. **Research software only; no physical device control, clinical claims or new biological observations.**

## Quick start (Ubuntu/Linux, virtual demo)

Requires Python 3.11+, Git, curl and Node.js 22.12+ (22.x recommended). Install Node separately using the official distribution or a version manager. No CUDA, Ollama, Conda or private research data is required for the manual synthetic demo.

```bash
git clone https://github.com/we66530/ARLab.git
cd ARLab
bash install.sh
bash launch.sh
```

Open [Control Center](http://127.0.0.1:5177/control.html) and [3D laboratory](http://127.0.0.1:5177/). The backend listens on 127.0.0.1:8526. Keep the terminal open; Ctrl+C stops the launcher. Local-only: no user authentication; do not expose these ports to a network.

1. Create a project with compound `DEMO compound`, objective `Synthetic software validation` and your reviewer ID.
2. Click **Create isolated synthetic demo snapshot** under Available inputs.
3. Choose `replay_pipeline`, the synthetic snapshot, Holdout, Manual, one round, qPCR, speed 4, approve and execute. Select the approved candidate if required.
4. Open the 3D laboratory in another tab. After all virtual tasks finish, the historical demo result should be 2.1 (`synthetic_demo`), not a biological finding.

## Architecture

Literature and reviewed biological evidence + docking/MD and quantitative molecular analysis → reviewed evidence snapshot → bounded AI decision or manual selection → virtual device scheduler → historical replay → project report. SQLite saves projects and task status. See [detailed workflow and scope](README-original.md).

## Optional scientific tools (experimental installation)

The lightweight demo does not install large scientific dependencies. For MD/docking/analysis, use an existing compatible Conda environment or try:

```bash
conda env create -f environment-science.yml
conda activate arlab-science
export ARLAB_PYTHON="$(command -v python)"
export ARLAB_DOCK_PYTHON="$ARLAB_PYTHON"
bash launch.sh
```

This environment specification is a starting point, not a solved or GPU-validated lockfile. OpenFF Sage 2.2.1, GAFF2 2.11, AM1-BCC/AmberTools, Meeko's `mk_export.py`, CUDA-compatible OpenMM and a matching NVIDIA driver are required for relevant workflows. Verify their availability locally before use. P2Rank/fpocket/PLIP and upstream preparation may require separate installation; legacy dashboard links require the corresponding services, which are not started by this launcher. Some workflows require reviewed input manifests from prior ARLab versions. See README-original.md for details. For AI, separately install Ollama, start its localhost API and pull a supported model (e.g. `qwen3:30b-a3b-instruct-2507-q4_K_M` if available and hardware permits); verify `curl http://127.0.0.1:11434/api/tags`. Models are not bundled. Manual demo mode does not need Ollama.

## Existing ARLab installation

The portable launcher defaults to `./data` (ignored by Git); it does not mount disks or touch existing results. To deliberately reuse a mounted legacy installation, set `ARLAB_BIO_ROOT`, `ARLAB_MD_ROOT`, `ARLAB_V07_ROOT`, `ARLAB_PYTHON` and `ARLAB_DOCK_PYTHON` to the corresponding existing paths before launching. Stop old v1.0 before starting another instance on the same ports. Back up existing research data separately. The old launcher is retained as `launch-legacy.sh` for reference; it assumes the original owner's layout.

## Tests

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements-test.txt
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q --ignore=adapters
(cd adapters/arlab_v0814 && PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q)
(cd adapters/arlab_v079 && PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q test_agent.py)
```

Tests use synthetic fixtures. Real scientific runs, GPU compatibility and browser rendering depend on the local environment. The existing validation report refers to the original v1.0 build; see RELEASE_VALIDATION.md for this portability packaging validation.

## Data and licensing

No real research archive, model weights, experimental patient data, credentials, local database, trajectories or proprietary software are intended to be included. Synthetic demo data are labelled. Do not commit `data/`, raw research files or credentials. Review third-party dependency terms before redistribution. A source-code license has not yet been selected by the maintainer; public availability does not grant a general license to redistribute or modify. Maintainer should select a license before inviting external reuse. No warranty or clinical validation is implied.
