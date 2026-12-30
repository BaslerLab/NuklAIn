# User-friendly isolated-folder installer wrapper for NuklAIn (Windows PowerShell).
# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

[CmdletBinding()]
param(
    [string]$Prefix = "",
    [ValidateSet("auto", "uv", "venv", "offline")]
    [string]$Mode = "auto",
    [string]$Wheel = "",
    [string]$Wheelhouse = "",
    [string]$OfflineEnv = "",
    [string]$LinkDir = "",
    [string]$Python = "",
    [switch]$Force,
    [switch]$Json
)

$ErrorActionPreference = "Stop"

$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$InstallerPy = Join-Path $ScriptDir "scripts\install_nuklain.py"
if (-not (Test-Path $InstallerPy)) {
    throw "NuklAIn installer script not found at $InstallerPy"
}

function Test-Py312Plus {
    param([string]$ExePath, [string[]]$ExtraArgs = @())
    try {
        & $ExePath @ExtraArgs -c "import sys; raise SystemExit(0 if sys.version_info >= (3, 12) else 1)" *> $null
        return ($LASTEXITCODE -eq 0)
    } catch {
        return $false
    }
}

$PyExe = ""
$PyArgs = @()

if ($Python -and (Test-Path $Python)) {
    $PyExe = $Python
} elseif ($env:NUKLAIN_PYTHON -and (Test-Path $env:NUKLAIN_PYTHON)) {
    $PyExe = $env:NUKLAIN_PYTHON
} else {
    foreach ($name in @("python3.12", "python", "python3")) {
        $cmd = Get-Command $name -ErrorAction SilentlyContinue
        if ($cmd -and (Test-Py312Plus -ExePath $cmd.Source)) {
            $PyExe = $cmd.Source
            break
        }
    }
    if (-not $PyExe) {
        $uvCmd = Get-Command "uv" -ErrorAction SilentlyContinue
        if ($uvCmd) {
            $uvPy = (& $uvCmd.Source python find 3.12 2>$null | Select-Object -First 1)
            if ($uvPy -and (Test-Path $uvPy)) {
                $PyExe = $uvPy
            }
        }
    }
    if (-not $PyExe) {
        $pyLauncher = Get-Command "py" -ErrorAction SilentlyContinue
        if ($pyLauncher -and (Test-Py312Plus -ExePath $pyLauncher.Source -ExtraArgs @("-3.12"))) {
            $PyExe = $pyLauncher.Source
            $PyArgs = @("-3.12")
        }
    }
}

if (-not $PyExe) {
    throw "Python >= 3.12 is required (or install uv). Pass -Python or set `$env:NUKLAIN_PYTHON."
}

$ArgsList = @() + $PyArgs + @("-B", $InstallerPy, "--mode", $Mode)
if ($Prefix) { $ArgsList += @("--prefix", $Prefix) }
if ($Wheel) { $ArgsList += @("--wheel", $Wheel) }
if ($Wheelhouse) { $ArgsList += @("--wheelhouse", $Wheelhouse) }
if ($OfflineEnv) { $ArgsList += @("--offline-env", $OfflineEnv) }
if ($LinkDir) { $ArgsList += @("--link-dir", $LinkDir) }
if ($Python) { $ArgsList += @("--python", $Python) }
if ($Force) { $ArgsList += "--force" }
if ($Json) { $ArgsList += "--json" }

& $PyExe @ArgsList
exit $LASTEXITCODE
