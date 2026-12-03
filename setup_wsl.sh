#!/usr/bin/env bash
set -e

AMBER_ENV="${DNA_WORKFLOW_AMBER_ENV:-$HOME/.local/share/dna-amber/env}"

echo "=== 1/3 Checking GROMACS inside WSL ==="
GMX_BIN="$(command -v gmx || ls /opt/gromacs/*/bin/gmx 2>/dev/null | head -n1 || true)"
if [ -n "$GMX_BIN" ]; then
    echo "Found GROMACS: $GMX_BIN"
    "$GMX_BIN" --version | head -n 5 || true
else
    echo "GROMACS not found on PATH or /opt/gromacs/*/bin/gmx."
    echo "Recommended install on Ubuntu 24.04 (with AVX-512/CUDA or APT package):"
    echo "  sudo apt-get update && sudo apt-get install -y gromacs"
    echo "Or build GROMACS >= 2024 in /opt/gromacs/2025.4 for full HMR 4 fs support."
fi

echo ""
echo "=== 2/3 Setting up AmberTools + ParmEd + OL21 + OPC in $AMBER_ENV ==="
if [ -x "$AMBER_ENV/bin/tleap" ] && [ -x "$AMBER_ENV/bin/python" ]; then
    echo "Existing Amber environment found at $AMBER_ENV"
else
    mkdir -p "$(dirname "$AMBER_ENV")"
    if command -v micromamba >/dev/null 2>&1; then
        micromamba create -y -p "$AMBER_ENV" -c conda-forge ambertools parmed python=3.11
    elif command -v conda >/dev/null 2>&1; then
        conda create -y -p "$AMBER_ENV" -c conda-forge ambertools parmed python=3.11
    else
        echo "Installing local micromamba binary to ~/.local/bin/micromamba..."
        mkdir -p "$HOME/.local/bin"
        curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj -C "$HOME/.local/bin" --strip-components=1 bin/micromamba
        "$HOME/.local/bin/micromamba" create -y -p "$AMBER_ENV" -c conda-forge ambertools parmed python=3.11
    fi
fi

echo ""
echo "=== 3/3 Verifying ParmEd, leaprc.DNA.OL21, and leaprc.water.opc ==="
"$AMBER_ENV/bin/python" -c '
import pathlib, sys
import parmed
p = pathlib.Path(sys.executable).resolve().parent.parent
cmd = p / "dat/leap/cmd"
assert (p / "bin/tleap").is_file(), "tleap missing"
assert (cmd / "leaprc.DNA.OL21").is_file(), "leaprc.DNA.OL21 missing"
assert (cmd / "leaprc.water.opc").is_file(), "leaprc.water.opc missing"
print("Verified:", "ParmEd", parmed.__version__, "OL21 + OPC OK at", p)
'
echo ""
echo "WSL setup finished! Next, run install.ps1 in Windows PowerShell to update dna_workflow/config.local.json."
