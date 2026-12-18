# Historical workflow only. For the current paper run validation/reproduce.py.
$ErrorActionPreference = "Stop"
$repoRoot = Split-Path -Parent $PSScriptRoot
& python -B -X utf8 (Join-Path $repoRoot "code/replay/run_models.py") --root $repoRoot @args
exit $LASTEXITCODE
