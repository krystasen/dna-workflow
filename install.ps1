[CmdletBinding()]
param(
    [switch]$SkipDoS,
    [string]$PythonExe = "python"
)

$ErrorActionPreference = "Stop"
$RepoRoot = Split-Path -Parent $PSCommandPath
$VenvDir = Join-Path $RepoRoot ".venv"
$VenvPython = Join-Path $VenvDir "Scripts\python.exe"
$WorkflowDir = Join-Path $RepoRoot "dna_workflow"
$ConfigOut = Join-Path $WorkflowDir "config.local.json"

Write-Host "=== 1/5 Checking host Python ($PythonExe) ===" -ForegroundColor Cyan
$pyCheck = & $PythonExe -c "import sys; print(f'{sys.version_info.major}.{sys.version_info.minor}'); assert sys.version_info >= (3, 10)" 2>&1
if ($LASTEXITCODE -ne 0) {
    throw "Python >= 3.10 is required. Failed running '$PythonExe': $pyCheck"
}
Write-Host "Detected Python $pyCheck"

Write-Host "=== 2/5 Creating virtual environment (.venv) ===" -ForegroundColor Cyan
if (-not (Test-Path -LiteralPath $VenvPython)) {
    & $PythonExe -m venv $VenvDir
    if ($LASTEXITCODE -ne 0) { throw "Failed to create venv at $VenvDir" }
}
& $VenvPython -m pip install --upgrade pip
& $VenvPython -m pip install -r (Join-Path $RepoRoot "requirements-workflow.txt")
if ($LASTEXITCODE -ne 0) { throw "Failed to install workflow requirements." }

if (-not $SkipDoS) {
    Write-Host "Installing DoS numerical & plotting packages..." -ForegroundColor Cyan
    & $VenvPython -m pip install -r (Join-Path $RepoRoot "requirements-dos.txt")
    if ($LASTEXITCODE -ne 0) { throw "Failed to install DoS requirements." }
}

Write-Host "=== 3/5 Probing WSL2 / GROMACS / AmberTools / VMD ===" -ForegroundColor Cyan
$distro = "Ubuntu-24.04"
$gmx = "/opt/gromacs/2025.4/bin/gmx"
$amberEnv = ""
$vmdPath = ""

try {
    $wslList = (& wsl.exe --list --quiet 2>$null | ForEach-Object { ($_ -replace "`0", "").Trim() } | Where-Object { $_ })
    if ($wslList) {
        if ($wslList -contains "Ubuntu-24.04") {
            $distro = "Ubuntu-24.04"
        } else {
            $ubuntu = $wslList | Where-Object { $_ -match "^Ubuntu" } | Select-Object -First 1
            $distro = if ($ubuntu) { $ubuntu } else { $wslList[0] }
        }
        $probeCmd = 'echo GMX=$(command -v gmx || ls /opt/gromacs/*/bin/gmx 2>/dev/null | head -n1); echo AMBER=$([ -x "$HOME/.local/share/dna-amber/env/bin/tleap" ] && echo "$HOME/.local/share/dna-amber/env")'
        $probeOut = (& wsl.exe -d $distro --exec bash -lc $probeCmd 2>$null)
        foreach ($line in $probeOut) {
            if ($line -match "^GMX=(.+)$") { $gmx = $Matches[1].Trim() }
            if ($line -match "^AMBER=(.+)$" -and $Matches[1].Trim()) { $amberEnv = $Matches[1].Trim() }
        }
    }
} catch {
    Write-Warning "WSL probe skipped: $_"
}

foreach ($cand in @(
    "D:\software\vmd 1.9.3\vmd.exe",
    "C:\Program Files\University of Illinois\VMD\vmd.exe",
    "C:\Program Files (x86)\University of Illinois\VMD\vmd.exe"
)) {
    if (Test-Path -LiteralPath $cand) { $vmdPath = $cand; break }
}
if (-not $vmdPath) {
    $vmdCmd = Get-Command vmd -ErrorAction SilentlyContinue
    if ($vmdCmd) { $vmdPath = $vmdCmd.Source }
}

Write-Host "=== 4/5 Writing dna_workflow/config.local.json ===" -ForegroundColor Cyan
$cfgObj = [ordered]@{
    python       = $VenvPython
    dos_python   = $VenvPython
    distribution = $distro
    gmx          = $gmx
}
if ($amberEnv) { $cfgObj.amber_env = $amberEnv }
if ($vmdPath)  { $cfgObj.vmd = $vmdPath }
$cfgJson = $cfgObj | ConvertTo-Json -Depth 4
[System.IO.File]::WriteAllText($ConfigOut, $cfgJson + "`n", (New-Object System.Text.UTF8Encoding($false)))
Write-Host "Saved config: $ConfigOut"

Write-Host "=== 5/5 Running smoke tests ===" -ForegroundColor Cyan
Push-Location $WorkflowDir
try {
    & $VenvPython -m unittest test_runtime_config test_modified_bases test_mcp_server
    if ($LASTEXITCODE -ne 0) { throw "Smoke tests failed." }
} finally {
    Pop-Location
}

$mcpPath = (Join-Path $WorkflowDir "mcp_server.py").Replace("\", "\\")
$venvEscaped = $VenvPython.Replace("\", "\\")
Write-Host ""
Write-Host "Installation complete!" -ForegroundColor Green
Write-Host "  1. Start Web GUI:  powershell -ExecutionPolicy Bypass -File `"$WorkflowDir\launch_gui.ps1`""
Write-Host "  2. If WSL AmberTools/GROMACS is not yet configured, run inside WSL ($distro):"
Write-Host "       bash setup_wsl.sh"
Write-Host "  3. AI MCP client config:"
Write-Host @"
{
  "mcpServers": {
    "dna-workflow": {
      "command": "$venvEscaped",
      "args": ["-u", "$mcpPath"]
    }
  }
}
"@
