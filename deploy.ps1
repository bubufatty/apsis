$ErrorActionPreference = "Stop"
$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path

$Python = Get-Command python -ErrorAction SilentlyContinue
if (-not $Python) {
    $Python = Get-Command python3 -ErrorAction SilentlyContinue
}
if (-not $Python) {
    throw "Python 3.9+ is required but was not found on PATH."
}

& $Python.Source (Join-Path $ScriptDir "deploy.py") @args
exit $LASTEXITCODE
