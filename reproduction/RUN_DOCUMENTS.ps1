# MINT portable entry point. Run from any directory.
$ErrorActionPreference = "Stop"
& python "$PSScriptRoot/03_code/run_documents.py" --root "$PSScriptRoot"
exit $LASTEXITCODE
