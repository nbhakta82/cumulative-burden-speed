# data/

| Path | What it is | In the repository? |
|---|---|---|
| `build_test_data.py` | Builds every test task from the dummy data and the cohort files; states the rules | yes |
| `synthetic/` | 11 small made-up inputs for the robustness test, mostly found by the independent verification | yes |
| `workloads/` | The test tasks the script writes: `dummy`, `edge`, `robust`, `hl`, `sjlife` | **no** |

`workloads/hl` and `workloads/sjlife` hold deidentified patient-level ages and event times (identifiers replaced by 1, 2, 3, ...), used with
IRB and PI approval. They are excluded by `.gitignore` and stay on the computers where they were built. Rebuild them with
`python data/build_test_data.py`, which needs the cohort files (see the script's header).
