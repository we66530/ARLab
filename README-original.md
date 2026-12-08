# ARLab v1.0 Unified Research Control — local virtual-only release

This package is a new workspace (`arlab_v100`); existing installations, ports and source results remain unchanged. It incorporates the real v0.9.9 Three.js laboratory and evidence/replay engine, v0.8.14 MD tools, v0.9 retrospective benchmark and v0.7.9 docking engine. It is not a physical laboratory controller or a validated pharmacology model.

## Install / launch

```bash
if ! mountpoint -q /mnt/arlab; then bash ~/bin/mount_arlab.sh; fi
mountpoint -q /mnt/arlab || exit 1
source /mnt/arlab/scripts/arlab_env.sh
conda activate /mnt/arlab/envs/arlab_complex_md
cd /mnt/arlab/workspace
unzip -n ~/Downloads/ARLab_v100.zip
cd arlab_v100
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q --ignore=adapters
bash launch.sh
```
Open http://127.0.0.1:5177/control.html (control center), http://127.0.0.1:5177/ (live virtual laboratory) and http://127.0.0.1:8526/api/control/health (health JSON). The frontend uses Vite 7 and Three.js 0.180; use Node 22.12+ in the 22.x line or a compatible newer version. The first launch installs frontend dependencies if node_modules does not exist. Only loopback access is intended. Ollama is separately managed: `curl http://127.0.0.1:11434/api/tags`; if needed `sudo systemctl start ollama`. Do not expose these services to a network: no authentication or user-level isolation.

Optional environment overrides: `ARLAB_BIO_ROOT` (default `/mnt/arlab/results/arlab_v09`), `ARLAB_MD_ROOT` (default `/mnt/arlab/results/arlab_v08`), `ARLAB_V07_ROOT` (default sibling `arlab_v07`), `ARLAB_DOCK_PYTHON` (default `/mnt/arlab/envs/arlab_docking/bin/python`). The docking worker expects Vina and Meeko (including mk_export.py) installed in that environment. All other workers use the server Python in arlab_complex_md. Existing v0.9.7 and v0.9.9 snapshots can be opened; v1-created snapshots use origin `v099` internally for frontend compatibility, old v0.9.9 snapshots use `v099legacy`.

## First end-to-end test (no Ollama or MD GPU required)

1. In control.html create project with compound **DEMO compound**, objective `Synthetic end-to-end software test`, reviewer your ID.
2. Under Available inputs click Create isolated synthetic demo snapshot. Click Refresh if needed.
3. Select `replay_pipeline`. Pick the new synthetic snapshot, holdout, manual, 1 round, qPCR, speed 4, approve, execute. The only approved query is automatically populated; check its condition metadata. Open 3D page in another tab.
4. Wait for virtual task completion (the app shows status/progress). Historical result should be 2.1, synthetic_demo, not real biology. The project state should show COMPLETED step and READY project, pipeline report path/hash. `report` creates a separate project-level JSON and Markdown report. Download the project audit JSON.
5. Restart server; the project and results remain on disk. An in-flight tool is marked INTERRUPTED on startup, never automatically resubmitted. Inspect its `worker.log`, output manifests and event files before approving another action. Cancel applies only to virtual lab, not external MD/docking workers; model calls may need to finish before cancellation takes effect.

## Reviewed research workflow

- `literature`: Europe PMC search (max 50), results are indexed in project state. `acquire`: archive selected article abstract or open-access XML. `extract`: select exact source block IDs, local Qwen returns a proposed record set, not confirmed observations. `review`: read original passages and proposal, explicitly confirm primary data, complete experimental conditions, field-to-quote mapping. For edits before review use v0.9.4 port 8523; saved proposal is compatible. The project does not automatically classify review literature as primary evidence. Source study IDs and split are validated by existing evidence layer.
- Protein/compound retrieval, chain/charge-state preparation and pocket prediction still use v0.7.9 (8515); prepared receptor and ligand manifests appear in inventory. `dock`: choose reviewed prepared IDs and box center/size, scientific rationale, identity review. Vina fixed 8 CPU / exhaustiveness 32 / seed 42, 9 poses. Source prep receptor manifest hashes PDBQT but older versions do not hash cleaned PDB; current input hash is recorded and explicit receptor/coordinate consistency review is required. `fresh_md`: choose a completed docking pose, force field, production steps (100–500k), report interval, seed, review. Fixed 300 K, 1.2 nm padding, 0.15 M salt, 2 fs, 1,000 NVT and NPT steps each, preserved chemical state, CUDA. This is engineering-scale MD; use `production` for staged 500 ps equilibration. Review the target/ligand identities and coordinate frame yourself.
- `dynamic`, `extended`, `endpoint` (CPU, max 10 frames), `molecular_pipeline` (dynamic + extended + optional endpoint), `guided_pipeline` (molecular pipeline + optional observed cross-scale snapshot). The guided pipeline persists completed substeps and fails without fabricating if no eligible reviewed biological records. Optional snapshot requires explicit target/compound identity mapping and matching reviewed records. Extended rules and MM/GBSA remain exploratory, as documented by previous modules. `extend`, `production`, `replicate`, `compare`, `concatenate`, `autonomous_md` wrap existing reviewed routines. The AI MD loop only extends or asks for human review; max 5 rounds, max 500k steps/round; it uses newest segment evidence, not concatenated trajectory. Concatenation output is analysis-only; the unified inventory currently selects original/continuation runs only, so use 8521 for analysis of concatenated trajectories. `benchmark`: one reviewed 1IEP case, uses default reference SDF in benchmark_1iep; manual confirmation of receptor frame and reference is required. Vina-only or optional AI. Not a prospective/generalization benchmark.
- `snapshot`: reviewed compound association, optionally attach matched MD, dynamic report ID and endpoint report ID; if no MD selected, produces biological-only snapshot. `replay_pipeline`: choose snapshot, approved historical query IDs, manual or Qwen, bounded rounds, explicit approval, virtual station. Holdout outcome is not provided to AI; adaptive feedback only in development. No new wet-lab protocol or data generated. `report`: deterministic project provenance report with tool result metrics, paths and hashes, not an automatic causal scientific conclusion.

## Persistence & GPU coordination

New project DB and tool logs: `$ARLAB_BIO_ROOT/v100/research.sqlite3`, `v100/<project_id>/<step_id>/`; virtual lab snapshots/runs under `v100/lab/`; sources, proposals and reviews in the original shared biological root; docking and MD outputs under existing v07/v08 directories, unique run IDs. Source results are not overwritten. The SQLite DB is transactional; copy it only with server stopped or use SQLite backup API. A v1 server lock prevents duplicate control instances. A file lock serializes v1 jobs; MD/docking subprocesses inherit the lock so a surviving worker keeps the lock after server restart. GPU actions check Ollama /api/ps and refuse if models are loaded, rather than stopping other processes. The MD loop asks Ollama to unload with keep_alive=0 and checks after decision. Older dashboards/external jobs do not participate in this lock; manually avoid simultaneous use and check `nvidia-smi`. This is not a global VRAM reservation. No unattended restart/resume of an interrupted job, no parallel scheduling, no physical adapter implemented.

## Validation performed during packaging

- 40 tests in control/evidence/virtual lab suite including real synthetic DCD worker subprocess (50% contact and H-bond), durable project, interrupted state, approved tool, source path, lock, report, replay and legacy snapshot tests.
- 29 inherited MD tests and 7 inherited docking agent tests in separate module suites. Python 3.11 grammar, Bash and JS syntax checks. HTTP integration with temporary archive, synthetic manual replay and project report.
- No OpenMM, Streamlit, Vina, live Ollama or GPU in this development runtime. Browser/WebGL rendering and actual external API/network scientific runs are not verified here. Real Kartogenin biological values are not included. All 1IEP / FLNA real data remain on the user's machine. No fabricated benchmark results.

Advanced test commands:
```bash
(cd adapters/arlab_v0814 && PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q)
(cd adapters/arlab_v079 && PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q test_agent.py)
```
MD test dependencies already used by arlab_complex_md: numpy, pandas, mdtraj, rdkit, pytest. Test paths are temporary. Do not use the synthetic sample as observed data.
