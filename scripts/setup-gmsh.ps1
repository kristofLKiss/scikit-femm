param(
    [string]$PythonPath = "python"
)

$ErrorActionPreference = "Stop"
$version = "4.14.1"
$sdkName = "gmsh-$version-Windows64-sdk"
$archiveUrl = "https://gmsh.info/bin/Windows/gmsh-$version-Windows64-sdk.zip"
$installRoot = Join-Path $env:LOCALAPPDATA "scikit-femm\gmsh\$version"
$libRoot = Join-Path $installRoot "lib"
$dllPath = Join-Path $libRoot "gmsh-4.14.dll"
$apiPath = Join-Path $libRoot "gmsh.py"

if (-not (Test-Path -LiteralPath $dllPath) -or -not (Test-Path -LiteralPath $apiPath)) {
    $workRoot = Join-Path ([System.IO.Path]::GetTempPath()) ([guid]::NewGuid().ToString())
    $archivePath = Join-Path $workRoot "$sdkName.zip"
    New-Item -ItemType Directory -Path $workRoot | Out-Null
    try {
        Invoke-WebRequest -Uri $archiveUrl -OutFile $archivePath
        Expand-Archive -LiteralPath $archivePath -DestinationPath $workRoot
        $sdkLib = Join-Path (Join-Path $workRoot $sdkName) "lib"
        if (-not (Test-Path -LiteralPath (Join-Path $sdkLib "gmsh-4.14.dll"))) {
            throw "The downloaded Gmsh SDK does not contain the expected 4.14 native library."
        }
        New-Item -ItemType Directory -Path $libRoot -Force | Out-Null
        Copy-Item -Path (Join-Path $sdkLib "*") -Destination $libRoot -Recurse -Force
    }
    finally {
        Remove-Item -LiteralPath $workRoot -Recurse -Force -ErrorAction SilentlyContinue
    }
}

$env:PYTHONPATH = if ($env:PYTHONPATH) { "$libRoot;$env:PYTHONPATH" } else { $libRoot }
$env:PATH = "$libRoot;$env:PATH"
& $PythonPath -c "import gmsh; assert gmsh.__version__ == '$version', gmsh.__version__; gmsh.initialize(); gmsh.finalize(); print('Gmsh API/native SDK ${version}: OK')"
if ($LASTEXITCODE -ne 0) {
    throw "Gmsh Python API/native-library validation failed (exit code $LASTEXITCODE)."
}
Write-Host "Use this PowerShell session for pip install, pytest, and example runs."
