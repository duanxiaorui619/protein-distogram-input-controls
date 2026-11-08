# Clean-room report

- Clean path: `D:\桌面\MINT clean 核验\PROTEIN_PAPER_PORTABLE` (Chinese + space); cwd outside: `D:\桌面\MINT clean 核验\outside_cwd`; PYTHONPATH/PYTHONHOME cleared.
- T6 RUN_REPRODUCE exit=0; comparison PASS=True.
- T6 RUN_MODELS exit=0; relocation identity PASS=True.
- T6 RUN_DOCUMENTS exit=0 (documents present; renderer not bundled).
- Negative tests: {"bad_argument": {"exit": 2, "pass_": true}, "missing_required_input": {"exit": 2, "pass_": true}, "corrupt_reference_cache": {"exit": 2, "pass_": true}, "missing_weight": {"exit": 1, "pass_": true}, "moved_root": {"exit": 1, "pass_": true}, "bad_output_cache_manifest": {"exit": 2, "pass_": true}}
- Environment: host Python/NumPy/Matplotlib (replay) and PyTorch (models); NOT self-contained.
