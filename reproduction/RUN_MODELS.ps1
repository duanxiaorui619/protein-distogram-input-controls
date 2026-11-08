# MINT portable entry point. Run from any directory.
$ErrorActionPreference = "Stop"
& python "$PSScriptRoot/03_code/run_models.py" --root "$PSScriptRoot"
exit $LASTEXITCODE
