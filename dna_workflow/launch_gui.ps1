[CmdletBinding()]
param(
    [ValidateRange(1, 65535)]
    [int]$Port = 8765,
    [switch]$NoBrowser
)

$root = Split-Path -Parent $PSCommandPath
$repoRoot = Split-Path -Parent $root
$configPath = Join-Path $root 'config.local.json'

function Resolve-WorkflowPython {
    if ($env:DNA_WORKFLOW_PYTHON -and (Test-Path -LiteralPath $env:DNA_WORKFLOW_PYTHON)) {
        return $env:DNA_WORKFLOW_PYTHON
    }
    if (Test-Path -LiteralPath $configPath) {
        try {
            $cfg = Get-Content -Raw -Encoding UTF8 -LiteralPath $configPath | ConvertFrom-Json
            if ($cfg.python -and (Test-Path -LiteralPath $cfg.python)) {
                return [string]$cfg.python
            }
        } catch {}
    }
    $candidates = @(
        (Join-Path $repoRoot '.venv\Scripts\python.exe'),
        'D:\data\DNA DoS\workflow_runtime\Scripts\python.exe'
    )
    foreach ($cand in $candidates) {
        if (Test-Path -LiteralPath $cand) { return $cand }
    }
    $cmd = Get-Command python -ErrorAction SilentlyContinue
    if ($cmd) { return $cmd.Source }
    throw "No suitable Python found. Run ..\install.ps1 first or set DNA_WORKFLOW_PYTHON."
}

$python = Resolve-WorkflowPython
if (-not (Test-Path -LiteralPath (Join-Path $root 'gui_server.py'))) { throw 'gui_server.py not found.' }
$launchArgs = @('-u', (Join-Path $root 'gui_server.py'), '--host', '127.0.0.1', '--port', "$Port")
if (-not $NoBrowser) { $launchArgs += '--open-browser' }
& $python @launchArgs
