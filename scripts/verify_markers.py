"""Check every gene in a curated marker file against the PanglaoDB marker table.

Each cell type in resources/markers/<tissue>.yaml lists the PanglaoDB cell type(s) it is
sourced from (panglaodb_cell_types) and a short list of genes. A gene passes if PanglaoDB lists
it as a marker of at least one of those cell types for the dataset's species. The script also
reports PanglaoDB's own fields for each gene (canonical marker flag, sensitivity, specificity),
so the choice of genes can be explained.

The PanglaoDB file is downloaded by hand (the site blocks scripted downloads) to
data/external/PanglaoDB_markers_27_Mar_2020.tsv.gz. Its SHA-256 is printed so it can be
recorded in the marker file and data/manifest.yaml.

A cell type may also list paper_genes: genes that PanglaoDB does not back, each tied to a
named paper in paper_sources and to the place in that paper where the statement is made. These
are reported in the TSV with their source and are not counted as failures.

Usage:
    python scripts/verify_markers.py resources/markers/pbmc.yaml --species Hs
Exit code 1 if any gene or cell type name cannot be verified.
"""

from __future__ import annotations

import argparse
import difflib
import hashlib
import sys
from pathlib import Path

import pandas as pd
import yaml

PANGLAO = Path("data/external/PanglaoDB_markers_27_Mar_2020.tsv.gz")
PANGLAO_PAGE = "https://panglaodb.se/markers.html"
MANIFEST = Path("data/manifest.yaml")


def register_in_manifest(path: Path, digest: str) -> None:
    """Record the hand-downloaded file in data/manifest.yaml under 'external'."""
    manifest = yaml.safe_load(MANIFEST.read_text()) if MANIFEST.exists() else {}
    entry = {
        "path": str(path),
        "source_page": PANGLAO_PAGE,
        "size_bytes": path.stat().st_size,
        "sha256": digest,
        "how_obtained": "downloaded by hand in a browser (the site blocks scripted downloads)",
    }
    ext = manifest.setdefault("external", {})
    if ext.get("panglaodb_markers", {}).get("sha256") not in (None, digest):
        sys.exit("PanglaoDB file checksum differs from the one in data/manifest.yaml")
    ext["panglaodb_markers"] = entry
    header = "".join(line + "\n" for line in MANIFEST.read_text().splitlines() if line.startswith("#"))
    MANIFEST.write_text(header + yaml.safe_dump(manifest, sort_keys=True))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("marker_file", type=Path)
    ap.add_argument("--species", choices=["Hs", "Mm"], required=True)
    ap.add_argument("--panglao", type=Path, default=PANGLAO)
    args = ap.parse_args()

    digest = hashlib.sha256(args.panglao.read_bytes()).hexdigest()
    print(f"PanglaoDB file: {args.panglao}  sha256 {digest}")
    register_in_manifest(args.panglao, digest)
    spec_sha = yaml.safe_load(args.marker_file.read_text())["source"].get("sha256")
    if spec_sha != digest:
        sys.exit(f"marker file records sha256 {spec_sha}, but the PanglaoDB file is {digest}")
    db = pd.read_csv(args.panglao, sep="\t")
    db = db[db["species"].astype(str).str.contains(args.species)]
    db["gene_upper"] = db["official gene symbol"].astype(str).str.upper()
    all_types = sorted(db["cell type"].unique())

    spec = yaml.safe_load(args.marker_file.read_text())
    sens = f"sensitivity_{'human' if args.species == 'Hs' else 'mouse'}"
    spec_col = f"specificity_{'human' if args.species == 'Hs' else 'mouse'}"
    rows, failures = [], 0
    for name, entry in spec["cell_types"].items():
        ptypes = entry["panglaodb_cell_types"]
        for pt in ptypes:
            if pt not in all_types:
                close = difflib.get_close_matches(pt, all_types, n=5, cutoff=0.4)
                print(f"[FAIL] {name}: PanglaoDB has no cell type {pt!r}. Close matches: {close}")
                failures += 1
        sub = db[db["cell type"].isin(ptypes)]
        for gene in entry["genes"]:
            hit = sub[sub["gene_upper"] == gene.upper()]
            ok = not hit.empty
            failures += not ok
            rows.append(
                {
                    "cell_type": name,
                    "gene": gene,
                    "in_panglaodb": ok,
                    "panglaodb_cell_type": "; ".join(hit["cell type"]) if ok else "",
                    "canonical_marker": "; ".join(hit["canonical marker"].astype(str)) if ok else "",
                    sens: "; ".join(f"{v:.2f}" for v in hit[sens]) if ok else "",
                    spec_col: "; ".join(f"{v:.3f}" for v in hit[spec_col]) if ok else "",
                }
            )
        # Genes taken from a named paper cannot be checked against PanglaoDB. They are listed with
        # the paper and the location of the statement, which was read by hand.
        for item in entry.get("paper_genes", []):
            rows.append(
                {
                    "cell_type": name,
                    "gene": item["gene"],
                    "in_panglaodb": False,
                    "panglaodb_cell_type": "",
                    "canonical_marker": "",
                    sens: "",
                    spec_col: "",
                    "paper_source": item["source"],
                    "paper_evidence": item["evidence"],
                }
            )
    report = pd.DataFrame(rows).fillna("")
    out = args.marker_file.with_suffix(".verification.tsv")
    report.to_csv(out, sep="\t", index=False)
    print(report.to_string(index=False))
    print(f"\nwrote {out}")
    if failures:
        sys.exit(f"{failures} item(s) not verified")
    print("all genes verified")


if __name__ == "__main__":
    main()
