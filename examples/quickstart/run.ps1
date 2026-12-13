$ErrorActionPreference = 'Stop'

$request = [IO.File]::ReadAllText((Join-Path $PSScriptRoot 'request.txt')).Trim()
$expected = [IO.File]::ReadAllText((Join-Path $PSScriptRoot 'expected_output.txt'))

# Keep stdout intact, including trailing spaces and the final newline.
# File redirection also works where PowerShell cannot open a named pipe.
$repoRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../..')).Path
$actualPath = [IO.Path]::GetTempFileName()
try {
    $moon = Start-Process -FilePath moon -ArgumentList "run cmd/main -- $request" `
        -WorkingDirectory $repoRoot -NoNewWindow -Wait -PassThru -RedirectStandardOutput $actualPath
    $actual = [IO.File]::ReadAllText($actualPath).Replace("`r`n", "`n")
    if ($moon.ExitCode -ne 0) {
        [Console]::Error.WriteLine($actual)
        exit $moon.ExitCode
    }
} finally {
    Remove-Item -LiteralPath $actualPath
}

$expected = $expected.Replace("`r`n", "`n")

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
