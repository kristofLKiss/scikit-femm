"""Keep CI wheel builds independent of packages installed in the runner."""
from pathlib import Path
import shlex


def test_ci_wheel_build_uses_build_isolation():
    workflow = (Path(__file__).resolve().parents[1] /
                '.github/workflows/tests.yml').read_text(encoding='utf-8')
    commands = [shlex.split(line.strip()) for line in workflow.splitlines()
                if line.strip().startswith('python -m pip wheel ')]
    assert len(commands) == 1
    command = commands[0]
    # Editable installs provision setuptools only in a temporary build env.
    # A fresh Python 3.12 runner need not have that backend installed itself.
    assert '--no-build-isolation' not in command
    assert '--no-deps' in command  # Runtime dependencies were installed earlier.
    assert command[-1] == '.'
