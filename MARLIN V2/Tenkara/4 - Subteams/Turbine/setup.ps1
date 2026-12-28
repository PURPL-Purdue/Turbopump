[CmdletBinding()]
param(
    [string]$EnvironmentFile = (Join-Path $PSScriptRoot "environment.yml")
)

$ErrorActionPreference = "Stop"
$envName = "turbopump"

if (-not (Get-Command conda -ErrorAction SilentlyContinue)) {
    throw "Conda was not found. Open a Conda-enabled shell or add Conda to PATH."
}
if (-not (Test-Path $EnvironmentFile)) {
    throw "Environment file not found: $EnvironmentFile"
}

Write-Host "Creating Conda environment '$envName' from '$EnvironmentFile'..."
conda env create --file $EnvironmentFile
if ($LASTEXITCODE -ne 0) {
    throw "Environment creation failed (exit code $LASTEXITCODE). If the environment already exists, remove it or update it manually."
}

Write-Host "`nEnvironment created."
Write-Host "Activate it in this PowerShell session with:"
Write-Host "  conda activate $envName"
