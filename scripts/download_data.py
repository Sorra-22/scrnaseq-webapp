"""Download the 10x datasets named in configs/*.yaml and record them in data/manifest.yaml.

For each config, the file at dataset.url is saved to data/raw/<dataset_id>/<filename>.
The manifest stores the URL, file size in bytes, SHA-256 checksum and download time.

If a file is already present and listed in the manifest, its checksum is recomputed
and compared to the manifest. A mismatch is an error: the data changed under us.

Usage:
    python scripts/download_data.py                       # every config in configs/
    python scripts/download_data.py --config configs/pbmc10k.yaml
"""

from __future__ import annotations

import argparse
import hashlib
import sys
import urllib.request
from datetime import UTC, datetime
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
MANIFEST = DATA_DIR / "manifest.yaml"
CHUNK = 1 << 20  # 1 MiB


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def load_manifest() -> dict:
    if MANIFEST.exists():
        return yaml.safe_load(MANIFEST.read_text()) or {"datasets": {}}
    return {"datasets": {}}


def save_manifest(manifest: dict) -> None:
    header = (
        "# Written by scripts/download_data.py. Do not edit by hand.\n"
        "# One entry per dataset: source URL, size in bytes, SHA-256, download time (UTC).\n"
    )
    MANIFEST.write_text(header + yaml.safe_dump(manifest, sort_keys=True))


def download(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "scpipe-download/1.0"})
    with urllib.request.urlopen(req, timeout=60) as resp, open(tmp, "wb") as out:
        expected = int(resp.headers.get("Content-Length", 0))
        written = 0
        for block in iter(lambda: resp.read(CHUNK), b""):
            out.write(block)
            written += len(block)
    if expected and written != expected:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"incomplete download for {url}: {written} of {expected} bytes")
    tmp.rename(dest)


def process(config_path: Path, manifest: dict) -> None:
    cfg = yaml.safe_load(config_path.read_text())
    ds = cfg["dataset"]
    ds_id, url, filename = ds["id"], ds["url"], ds["filename"]
    dest = RAW_DIR / ds_id / filename
    entry = manifest["datasets"].get(ds_id)

    if dest.exists() and entry:
        digest = sha256_of(dest)
        if digest != entry["sha256"]:
            sys.exit(f"[{ds_id}] checksum mismatch: file {digest} vs manifest {entry['sha256']}")
        print(f"[{ds_id}] present, checksum verified ({digest[:12]}...)")
        return

    print(f"[{ds_id}] downloading {url}")
    download(url, dest)
    digest = sha256_of(dest)
    if entry and entry.get("sha256") and entry["sha256"] != digest:
        sys.exit(f"[{ds_id}] re-downloaded file does not match manifest checksum")

    manifest["datasets"][ds_id] = {
        "url": url,
        "path": str(dest.relative_to(REPO_ROOT)),
        "size_bytes": dest.stat().st_size,
        "sha256": digest,
        "downloaded_at": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    print(f"[{ds_id}] saved {dest.stat().st_size:,} bytes, sha256 {digest[:12]}...")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--config", type=Path, action="append", help="config file(s); default: all in configs/"
    )
    args = parser.parse_args()
    configs = args.config or sorted((REPO_ROOT / "configs").glob("*.yaml"))
    if not configs:
        sys.exit("no configs found")

    manifest = load_manifest()
    for cfg in configs:
        process(Path(cfg), manifest)
        save_manifest(manifest)  # save after each dataset so a later failure keeps earlier entries


if __name__ == "__main__":
    main()
