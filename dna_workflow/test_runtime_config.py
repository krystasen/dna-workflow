"""Tests for portable runtime configuration and backward-compatible fallbacks."""
from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import runtime_config as rc


class RuntimeConfigTests(unittest.TestCase):
    def test_defaults_preserve_host_compatibility(self):
        env_clean = {k: v for k, v in os.environ.items() if not k.startswith("DNA_WORKFLOW_") and not k.startswith("DNA_DOS_")}
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, env_clean, clear=True):
            missing_cfg = Path(tmp) / "missing.json"
            self.assertEqual(rc.resolve_wsl_distribution(missing_cfg), rc.LEGACY_WSL_DISTRO)
            self.assertEqual(rc.resolve_gmx(missing_cfg), rc.LEGACY_GMX)
            self.assertEqual(rc.resolve_amber_env(missing_cfg), rc.LEGACY_AMBER_ENV)
            py = rc.resolve_runtime_python(missing_cfg, repo_root=Path(tmp))
            if rc.LEGACY_WORKFLOW_PYTHON.is_file():
                self.assertEqual(py, rc.LEGACY_WORKFLOW_PYTHON)
            else:
                self.assertEqual(py, Path(sys.executable))

    def test_config_file_and_venv_and_env_precedence(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = root / "config.local.json"
            cfg.write_text(json.dumps({
                "python": r"C:\custom\py.exe",
                "dos_python": r"C:\custom\dos_py.exe",
                "vmd": r"C:\custom\vmd.exe",
                "distribution": "Ubuntu-22.04",
                "gmx": "/usr/bin/gmx",
                "amber_env": "/opt/amber",
            }), encoding="utf-8")

            env_clean = {k: v for k, v in os.environ.items() if not k.startswith("DNA_WORKFLOW_") and not k.startswith("DNA_DOS_")}
            with patch.dict(os.environ, env_clean, clear=True):
                self.assertEqual(rc.resolve_runtime_python(cfg, root), Path(r"C:\custom\py.exe"))
                self.assertEqual(rc.resolve_dos_python(cfg, root), Path(r"C:\custom\dos_py.exe"))
                self.assertEqual(rc.resolve_vmd(cfg), Path(r"C:\custom\vmd.exe"))
                self.assertEqual(rc.resolve_wsl_distribution(cfg), "Ubuntu-22.04")
                self.assertEqual(rc.resolve_gmx(cfg), "/usr/bin/gmx")
                self.assertEqual(rc.resolve_amber_env(cfg), "/opt/amber")

            # Env vars must outrank config.local.json
            with patch.dict(os.environ, {
                **env_clean,
                "DNA_WORKFLOW_PYTHON": r"C:\env\py.exe",
                "DNA_DOS_PYTHON": r"C:\env\dos_py.exe",
                "DNA_WORKFLOW_VMD": r"C:\env\vmd.exe",
                "DNA_WORKFLOW_WSL_DISTRO": "Debian",
                "DNA_WORKFLOW_GMX": "/usr/local/bin/gmx_mpi",
                "DNA_WORKFLOW_AMBER_ENV": "/home/user/amber",
            }, clear=True):
                self.assertEqual(rc.resolve_runtime_python(cfg, root), Path(r"C:\env\py.exe"))
                self.assertEqual(rc.resolve_dos_python(cfg, root), Path(r"C:\env\dos_py.exe"))
                self.assertEqual(rc.resolve_vmd(cfg), Path(r"C:\env\vmd.exe"))
                self.assertEqual(rc.resolve_wsl_distribution(cfg), "Debian")
                self.assertEqual(rc.resolve_gmx(cfg), "/usr/local/bin/gmx_mpi")
                self.assertEqual(rc.resolve_amber_env(cfg), "/home/user/amber")

            # Local .venv auto-detection when no env/config override exists
            venv_py = root / ".venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
            venv_py.parent.mkdir(parents=True)
            venv_py.write_text("", encoding="utf-8")
            with patch.dict(os.environ, env_clean, clear=True):
                self.assertEqual(rc.resolve_runtime_python(root / "none.json", root), venv_py)
                self.assertEqual(rc.resolve_dos_python(root / "none.json", root), venv_py)


if __name__ == "__main__":
    unittest.main()
