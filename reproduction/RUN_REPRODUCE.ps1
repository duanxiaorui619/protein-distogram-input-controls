# MINT portable entry point. Run from any directory.
$ErrorActionPreference = "Stop"
& python "$PSScriptRoot/03_code/run_all.py" --root "$PSScriptRoot"
exit $LASTEXITCODE
