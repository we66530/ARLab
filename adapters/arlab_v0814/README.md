# ARLab v0.8.11–0.8.14

Separate dashboard on localhost:8521. Requires the existing `arlab_complex_md` environment. No change to existing runs or service manager. Source: v0.8.10 bundled code. Python 3.11 syntax supported.

## Install
```
bash ~/bin/mount_arlab.sh
mountpoint -q /mnt/arlab && cd /mnt/arlab/workspace && unzip -n ~/Downloads/ARLab_v0811_v0814.zip
conda activate /mnt/arlab/envs/arlab_complex_md
cd /mnt/arlab/workspace/arlab_v0814
python -m py_compile *.py
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q
bash launch.sh
```

## Smoke tests
1. MM/GBSA: choose completed 1IEP or reviewed single-connected-receptor complex, 10 frames, CPU. Inspect energies.csv and report.json. This is a single-trajectory endpoint score (original MM charge/LJ and exceptions, bonded cancellation, OBC2/mbondi2 + ACE, no entropy, implicit salt screening zero, dielectric 1/78.5). Uses OpenMM internal GB standard parameter API; version compatibility must be checked. No comparison with experimental affinity; frame SD is not independent-sample uncertainty. Disconnected receptor assemblies and unsupported elements are rejected. No actual OpenMM energy test was possible in development environment.
2. Extended fingerprint: source run, discard 0, stride 1. Includes previous contact and direct N/O H bonds, ionic-group atom proximity, carbon-only nonpolar proximity, aromatic parallel/T-shaped and cation-pi heuristics. No water bridges or metal coordination. Chemical classification is heuristic; inspect protonation and residue chemistry. Outputs in dynamic_interactions/<id>/chemical; base report preserved.
3. Production MD: choose completed run, 50,000 steps, interval 500, seed 43. Fresh preparation, restrained minimization and 100 ps NVT, four 100 ps NPT stages at k=5,1,0.2,0 kcal/mol/A^2. Production restraint force remains present but k=0. No guarantee of equilibration. Maximum 5M production steps per original run; extend via v0.8.10. Check state.csv and manifest. Do not run Ollama and CUDA MD concurrently without checking VRAM.
4. Concatenation: select a completed continuation tip. Follows parent manifest hashes and step ranges, checks topology/system/ligand hashes and DCD counts, writes new DCD and explicit timeline.csv (authoritative time; DCD header does not preserve physical sampling time). Output is analysis-only, not restart or replicate. No PBC reimaging of output; unit cells preserved. Original trajectories unchanged.
5. Autonomous loop: confirm Ollama health, choose source, 1–2 rounds, 50 frames per extension, no replicate initially, optional MM/GBSA off. Explicit scope approval required. AI chooses EXTEND_MD, REPLICATE_MD (if enabled/eligible), or REQUIRE_HUMAN_REVIEW. Budget includes production and replicate equilibration integrator steps. Decisions reference computed evidence; latest segment analyzed separately, not cumulative or independent inference. keep_alive=0 requests model unload before MD, but does not guarantee GPU availability. Advisory lock is only for this module. Synchronous execution; no persistent job queue or automatic interrupted-loop resumption. Child runs and failed reports remain for inspection.

## Outputs (ARLAB_MD_ROOT)
- mmgbsa/<id>/{energies.csv,report.json}
- dynamic_interactions/<id>/chemical/{features.csv,residues.csv,fingerprint.npz,report.json}
- complex_md_runs/<id>/ (new production and follow-up simulations)
- concatenated_md/<id>/{trajectory.dcd,topology.pdb,timeline.csv,manifest.json,...}
- research_loops/<id>/{report.json,round_XX/ai/...}

## Verification
29 local pytest cases passed (including inherited tests); Python 3.11 AST grammar checks. Tests use synthetic DCDs and mocked AI for scope rejection. Local Python 3.13; OpenMM, CUDA, Streamlit and Ollama real execution unavailable. No real FLNA energy or MD results supplied. For API reference: https://docs.openmm.org/latest/userguide/application/02_running_sims.html and https://github.com/openmm/openmm/blob/master/wrappers/python/openmm/app/internal/customgbforces.py
