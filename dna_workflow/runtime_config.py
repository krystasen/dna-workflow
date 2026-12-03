"""Portable runtime and environment path resolution for dna_workflow.

Resolution order preserves backward compatibility with the author's host machine
while allowing third-party deployments via environment variables, local `.venv`,
or `dna_workflow/config.local.json` (created automatically by `install.ps1`).
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import sys
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent
DEFAULT_CONFIG_PATH = HERE / "config.local.json"

LEGACY_WORKFLOW_PYTHON = Path(r"D:\data\DNA DoS\workflow_runtime\Scripts\python.exe")
LEGACY_DOS_PYTHON = Path(r"D:\data\DNA DoS\dos_runtime\Scripts\python.exe")
LEGACY_VMD = Path(r"D:\software\vmd 1.9.3\vmd.exe")
LEGACY_WSL_DISTRO = "Ubuntu-24.04"
LEGACY_GMX = "/opt/gromacs/2025.4/bin/gmx"
LEGACY_AMBER_ENV = "/home/chenz/.local/share/dna-amber/env"


def load_local_config(config_path: Path | None = None) -> dict[str, Any]:
    path = config_path or DEFAULT_CONFIG_PATH
    try:
        if path.is_file():
            data = json.loads(path.read_text(encoding="utf-8"))
            if isinstance(data, dict):
                return data
    except (OSError, json.JSONDecodeError):
        pass
    return {}


def _venv_python(repo_root: Path | None = None) -> Path:
    root = repo_root or REPO_ROOT
    if os.name == "nt":
        return root / ".venv" / "Scripts" / "python.exe"
    return root / ".venv" / "bin" / "python"


def resolve_runtime_python(
    config_path: Path | None = None,
    repo_root: Path | None = None,
) -> Path:
    env_val = os.environ.get("DNA_WORKFLOW_PYTHON", "").strip()
    if env_val:
        return Path(env_val)
    cfg_val = str(load_local_config(config_path).get("python", "")).strip()
    if cfg_val:
        return Path(cfg_val)
    venv_py = _venv_python(repo_root)
    if venv_py.is_file():
        return venv_py
    if LEGACY_WORKFLOW_PYTHON.is_file():
        return LEGACY_WORKFLOW_PYTHON
    return Path(sys.executable)


def resolve_dos_python(
    config_path: Path | None = None,
    repo_root: Path | None = None,
) -> Path:
    env_val = os.environ.get("DNA_DOS_PYTHON", "").strip()
    if env_val:
        return Path(env_val)
    cfg_val = str(load_local_config(config_path).get("dos_python", "")).strip()
    if cfg_val:
        return Path(cfg_val)
    venv_py = _venv_python(repo_root)
    if venv_py.is_file():
        return venv_py
    if LEGACY_DOS_PYTHON.is_file():
        return LEGACY_DOS_PYTHON
    return Path(sys.executable)


def resolve_vmd(config_path: Path | None = None) -> Path:
    env_val = os.environ.get("DNA_WORKFLOW_VMD", "").strip()
    if env_val:
        return Path(env_val)
    cfg_val = str(load_local_config(config_path).get("vmd", "")).strip()
    if cfg_val:
        return Path(cfg_val)
    if LEGACY_VMD.is_file():
        return LEGACY_VMD
    found = shutil.which("vmd")
    if found:
        return Path(found)
    for candidate in (
        Path(r"C:\Program Files\University of Illinois\VMD\vmd.exe"),
        Path(r"C:\Program Files (x86)\University of Illinois\VMD\vmd.exe"),
    ):
        if candidate.is_file():
            return candidate
    return LEGACY_VMD


def resolve_wsl_distribution(config_path: Path | None = None) -> str:
    env_val = os.environ.get("DNA_WORKFLOW_WSL_DISTRO", "").strip()
    if env_val:
        return env_val
    cfg_val = str(load_local_config(config_path).get("distribution", "")).strip()
    return cfg_val or LEGACY_WSL_DISTRO


def resolve_gmx(config_path: Path | None = None) -> str:
    env_val = os.environ.get("DNA_WORKFLOW_GMX", "").strip()
    if env_val:
        return env_val
    cfg_val = str(load_local_config(config_path).get("gmx", "")).strip()
    return cfg_val or LEGACY_GMX


def resolve_amber_env(config_path: Path | None = None) -> str:
    env_val = os.environ.get("DNA_WORKFLOW_AMBER_ENV", "").strip()
    if env_val:
        return env_val
    cfg_val = str(load_local_config(config_path).get("amber_env", "")).strip()
    return cfg_val or LEGACY_AMBER_ENV
