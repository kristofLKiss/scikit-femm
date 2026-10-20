"""Expose legacy Project import names when tests run from a checkout."""

import sys
import types
from pathlib import Path


_source = str(Path(__file__).resolve().parents[1] / "src")

project = sys.modules.setdefault("Project", types.ModuleType("Project"))
project.__path__ = [_source]

project_src = sys.modules.setdefault("Project.src", types.ModuleType("Project.src"))
project_src.__path__ = [_source]
