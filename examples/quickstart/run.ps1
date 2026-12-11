$ErrorActionPreference = 'Stop'

$root = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '../..'))
$request = [IO.File]::ReadAllText((Join-Path $PSScriptRoot 'request.txt')).Trim()
$expected = [IO.File]::ReadAllText((Join-Path $PSScriptRoot 'expected_output.txt'))

$startInfo = New-Object System.Diagnostics.ProcessStartInfo
$startInfo.FileName = (Get-Command moon -CommandType Application -TotalCount 1).Path
$startInfo.Arguments = "run --frozen cmd/main -- $request"
$startInfo.WorkingDirectory = $root
$startInfo.UseShellExecute = $false
$startInfo.RedirectStandardOutput = $true

$process = [Diagnostics.Process]::Start($startInfo)
try {
    $actual = $process.StandardOutput.ReadToEnd()
    $process.WaitForExit()
    $exitCode = $process.ExitCode
} finally {
    $process.Dispose()
}

if ($exitCode -ne 0) {
    [Console]::Error.WriteLine("moon exited with code $exitCode")
    exit $exitCode
}

$expected = $expected.Replace("`r`n", "`n")
$actual = $actual.Replace("`r`n", "`n")

if (-not [string]::Equals($expected, $actual, [StringComparison]::Ordinal)) {
    $expectedLines = $expected.Split("`n")
    $actualLines = $actual.Split("`n")
    $lineCount = [Math]::Max($expectedLines.Length, $actualLines.Length)
    for ($i = 0; $i -lt $lineCount; $i++) {
        if ($i -lt $expectedLines.Length -and $i -lt $actualLines.Length -and
            [string]::Equals($expectedLines[$i], $actualLines[$i], [StringComparison]::Ordinal)) {
            continue
        }
        [Console]::Error.WriteLine("Line $($i + 1)")
        if ($i -lt $expectedLines.Length) { [Console]::Error.WriteLine("- $($expectedLines[$i])") }
        if ($i -lt $actualLines.Length) { [Console]::Error.WriteLine("+ $($actualLines[$i])") }
    }
    exit 1
}

Write-Output 'OK: output matches expected_output.txt'
