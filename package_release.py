"""Build a clean, reproducible portable release ZIP and SHA256SUMS.txt."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
import zipfile


REPO_ROOT = Path(__file__).resolve().parent


def tracked_files(repo_root: Path) -> list[str]:
    proc = subprocess.run(
        ["git", "-C", str(repo_root), "ls-files"],
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    if proc.returncode != 0 or not proc.stdout.strip():
        raise RuntimeError(f"git ls-files failed: {proc.stderr}")
    return [line.strip() for line in proc.stdout.splitlines() if line.strip()]


def build_release(version: str, out_dir: Path) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    archive_root = f"dna-workflow-{version}"
    zip_path = out_dir / f"{archive_root}-portable.zip"
    sha_path = out_dir / "SHA256SUMS.txt"

    files = sorted(set(tracked_files(REPO_ROOT)))
    readme_src = REPO_ROOT / ".github" / "README.md"
    if not readme_src.is_file():
        raise FileNotFoundError(f"Missing public README: {readme_src}")

    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zf:
        for rel in files:
            src = REPO_ROOT / rel
            if not src.is_file():
                raise FileNotFoundError(f"Tracked file missing on disk: {src}")
            zf.write(src, f"{archive_root}/{rel}")
        # Mirror .github/README.md at archive root so unzipped downloads have a clear README.md
        if "README.md" not in files:
            zf.write(readme_src, f"{archive_root}/README.md")

    # Verify archive integrity
    with zipfile.ZipFile(zip_path, "r") as zf:
        bad = zf.testzip()
        if bad is not None:
            raise RuntimeError(f"Corrupt zip entry detected: {bad}")
        names = set(zf.namelist())
        for must_have in (
            f"{archive_root}/README.md",
            f"{archive_root}/install.ps1",
            f"{archive_root}/setup_wsl.sh",
            f"{archive_root}/dna_workflow/gui_server.py",
            f"{archive_root}/dna_workflow/mcp_server.py",
            f"{archive_root}/modified_base_library/catalog.json",
        ):
            if must_have not in names:
                raise RuntimeError(f"Missing expected archive entry: {must_have}")

    digest = hashlib.sha256(zip_path.read_bytes()).hexdigest()
    sha_path.write_text(f"{digest}  {zip_path.name}\n", encoding="utf-8")
    return zip_path, sha_path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", default="v2.1.0", help="Release tag/version prefix (e.g. v2.1.0)")
    parser.add_argument("--out-dir", type=Path, default=REPO_ROOT / "dist")
    args = parser.parse_args()
    zip_path, sha_path = build_release(args.version, args.out_dir.resolve())
    print(f"Created release archive: {zip_path} ({zip_path.stat().st_size} bytes)")
    print(f"Created checksum file:  {sha_path}")
    print(sha_path.read_text(encoding="utf-8").strip())
    return 0


if __name__ == "__main__":
    sys.exit(main())
