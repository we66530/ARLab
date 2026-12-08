# Portable GitHub packaging validation

- Original v1.0 source was repackaged with a portable launcher and default local data directory. The original README and launcher are retained for reference.
- Core tests: 40 passed; inherited MD: 29 passed; inherited docking agent: 7 passed (76 total). Runtime Python 3.13; Python 3.11 grammar parsed successfully.
- Bash syntax checks passed; a real localhost backend using a temporary `ARLAB_DATA_ROOT` returned HTTP 200 for state and inventory (22 tools) and created the SQLite file under the temporary data root.
- npm dependency installation/build, complete Conda environment solving, CUDA/OpenMM, Ollama, and GitHub Actions are not verified in this packaging runtime. The original build validation is not proof of those features.
- No lockfile was generated; first npm install resolves the declared dependency ranges. The public install recipe is a demo-first workflow, not a reproducible full scientific stack.
- Repository publishing and licensing remain maintainer actions. Do not publish private research data or credentials.
