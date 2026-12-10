# Release checklist: refuses to publish unless check / fmt / test are all clean.
# Usage:  powershell -File scripts/publish.ps1
$ErrorActionPreference = "Continue"
$env:Path = "$env:USERPROFILE\.moon\bin;$env:Path"
Set-Location (Split-Path $PSScriptRoot -Parent)

moon check --deny-warn
if ($LASTEXITCODE -ne 0) { Write-Error "moon check failed"; exit 1 }
moon fmt --check
if ($LASTEXITCODE -ne 0) { Write-Error "moon fmt --check failed"; exit 1 }
moon test
if ($LASTEXITCODE -ne 0) { Write-Error "moon test failed"; exit 1 }

$version = (Select-String -Path moon.mod -Pattern '^version = "(.+)"').Matches[0].Groups[1].Value
Write-Host "All checks passed. Publishing version $version to mooncakes.io ..."
moon publish
