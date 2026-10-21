"""PowerShell parser and cached Gmsh setup regressions, without downloads."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest


POWERSHELL=shutil.which('pwsh') or shutil.which('powershell')
pytestmark=pytest.mark.skipif(os.name!='nt' or POWERSHELL is None,
                             reason='Windows and PowerShell are required for this setup script.')
SCRIPT=Path(__file__).resolve().parents[1]/'scripts/setup-gmsh.ps1'


def test_gmsh_setup_is_valid_powershell():
    env={**os.environ,'SCRIPT_UNDER_TEST':str(SCRIPT)}
    command="""
$tokens = $null
$parseErrors = $null
[System.Management.Automation.Language.Parser]::ParseFile(
    $env:SCRIPT_UNDER_TEST, [ref]$tokens, [ref]$parseErrors) | Out-Null
if ($parseErrors.Count -gt 0) {
    $parseErrors | ForEach-Object { Write-Output $_.Message }
    exit 1
}
"""
    result=subprocess.run([POWERSHELL,'-NoProfile','-NonInteractive','-Command',command],
                          env=env,capture_output=True,text=True,timeout=30)
    assert result.returncode==0,result.stdout+result.stderr


@pytest.mark.parametrize('api_version,accepted',[('4.14.1',True),('4.15.0',False)])
def test_cached_setup_validates_api_version_and_lifecycle(tmp_path,api_version,accepted):
    # A controlled API exercises script execution without network/native loading.
    # The real matching SDK is additionally exercised in the local validation.
    lib=tmp_path/'scikit-femm/gmsh/4.14.1/lib'
    lib.mkdir(parents=True)
    (lib/'gmsh-4.14.dll').write_bytes(b'cached native marker')
    (lib/'gmsh.py').write_text(
        f"__version__ = {api_version!r}\n"
        "def initialize(): print('GMSH_INITIALIZED')\n"
        "def finalize(): print('GMSH_FINALIZED')\n",encoding='utf-8')
    env={**os.environ,'LOCALAPPDATA':str(tmp_path)}
    result=subprocess.run([POWERSHELL,'-NoProfile','-NonInteractive','-ExecutionPolicy','Bypass','-File',str(SCRIPT),
                           '-PythonPath',sys.executable],env=env,capture_output=True,text=True,timeout=30)
    if accepted:
        assert result.returncode==0,result.stdout+result.stderr
        assert 'Gmsh API/native SDK 4.14.1: OK' in result.stdout
        assert result.stdout.index('GMSH_INITIALIZED')<result.stdout.index('GMSH_FINALIZED')
    else:
        assert result.returncode!=0
        assert 'Gmsh Python API/native-library validation failed' in result.stderr
