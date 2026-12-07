#!/usr/bin/env python3
"""Generate or verify SHA-256 manifest for this reproducibility bundle.

Usage (from repository root):
    python scripts/generate_manifest.py
    python scripts/generate_manifest.py --check
"""
from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "MANIFEST.csv"
SKIP = {".git", "__pycache__"}
FIELDS = ["category", "file", "bytes", "sha256", "source_path"]

CATEGORY_FOR_DIR = {
    "scripts": "scripts",
    "outputs": "outputs",
    "documents": "documents",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def iter_files():
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(ROOT)
        if rel.name == MANIFEST.name or any(p in SKIP for p in rel.parts):
            continue
        yield path, rel


def load_old_sources() -> dict[str, str]:
    sources: dict[str, str] = {}
    if not MANIFEST.exists():
        return sources
    with MANIFEST.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            value = row.get("source_path", "generated")
            sources[row["file"]] = value
            sources.setdefault(Path(row["file"]).name, value)
    return sources


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="verify existing manifest")
    args = parser.parse_args()

    old_sources = load_old_sources()
    rows = []
    for path, rel in iter_files():
        top = rel.parts[0] if len(rel.parts) > 1 else "root"
        rows.append({
            "category": CATEGORY_FOR_DIR.get(top, top),
            "file": rel.as_posix(),
            "bytes": str(path.stat().st_size),
            "sha256": sha256(path),
            "source_path": old_sources.get(rel.as_posix(), "generated"),
        })
    rows.sort(key=lambda r: (r["category"], r["file"]))

    if args.check:
        failures = []
        with MANIFEST.open("r", encoding="utf-8-sig", newline="") as handle:
            recorded = {r["file"]: r for r in csv.DictReader(handle)}
        for row in rows:
            old = recorded.get(row["file"])
            if old is None:
                failures.append(f"missing: {row['file']}")
            elif old["sha256"] != row["sha256"] or old["bytes"] != row["bytes"]:
                failures.append(f"changed: {row['file']}")
        for name in recorded:
            if name not in {r["file"] for r in rows}:
                failures.append(f"extra: {name}")
        if failures:
            print("MANIFEST CHECK FAILED:")
            print("\n".join(failures))
            raise SystemExit(1)
        print(f"MANIFEST OK ({len(rows)} files)")
        return

    with MANIFEST.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {MANIFEST.relative_to(ROOT)} with {len(rows)} files")


if __name__ == "__main__":
    main()
