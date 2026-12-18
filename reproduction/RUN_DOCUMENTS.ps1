# Historical workflow only. For the current paper run validation/reproduce.py.
$ErrorActionPreference = "Stop"
$repoRoot = Split-Path -Parent $PSScriptRoot
& python -B -X utf8 (Join-Path $repoRoot "code/replay/run_documents.py") --root $repoRoot @args
exit $LASTEXITCODE
