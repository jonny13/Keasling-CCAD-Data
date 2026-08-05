#!/usr/bin/env python3
from __future__ import annotations

import argparse
import ast

import csv
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Tuple


@dataclass(frozen=True)
class DomainRange:
    label: str
    start: int
    stop: int


MODEL_SUFFIX_RE = re.compile(r"^(?P<base>.+)_model_\d+\.pdb$", re.IGNORECASE)


def sanitize_label(text: str) -> str:
    keep = []
    for ch in text:
        if ch.isalnum() or ch in ("-", "_"):
            keep.append(ch)
        else:
            keep.append("_")
    cleaned = "".join(keep).strip("_")
    return cleaned or "domain"


def normalize_pdb_name(name: str) -> str:
    """
    Normalize for matching between CSV pdb_filename and on-disk file names.
    Treat *_model_<n>.pdb as the same base entry regardless of n.
    """
    lowered = name.strip().lower()
    m = MODEL_SUFFIX_RE.match(lowered)
    if m:
        return f"{m.group('base')}.pdb"
    return lowered


def parse_annotations(value: str) -> List[DomainRange]:
    """
    Parse fragment_domain_annotations_parsed.
    Accepts Python literal list/dicts or JSON-like content.
    """
    if not value or not value.strip():
        return []

    parsed = ast.literal_eval(value)
    if not isinstance(parsed, list):
        raise ValueError("annotation cell is not a list")

    ranges: List[DomainRange] = []
    for i, item in enumerate(parsed, start=1):
        if not isinstance(item, dict):
            raise ValueError(f"annotation item #{i} is not an object")
        label = str(item.get("type", f"domain_{i}"))
        start_val = item.get("start")
        stop_val = item.get("stop", item.get("end"))
        if start_val is None or stop_val is None:
            raise ValueError(f"annotation item #{i} missing start/stop")
        start = int(start_val)
        stop = int(stop_val)
        if stop < start:
            raise ValueError(f"annotation item #{i} has stop < start ({start}..{stop})")
        ranges.append(DomainRange(label=label, start=start, stop=stop))
    return ranges


def load_annotations(csv_path: Path) -> Dict[str, List[DomainRange]]:
    by_pdb: Dict[str, List[DomainRange]] = {}
    with csv_path.open("r", newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        required = {"pdb_filename", "fragment_domain_annotations_parsed"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"CSV missing required columns: {', '.join(sorted(missing))}")

        for row_idx, row in enumerate(reader, start=2):
            pdb_name = (row.get("pdb_filename") or "").strip()
            if not pdb_name:
                continue

            raw = row.get("fragment_domain_annotations_parsed") or ""
            try:
                ranges = parse_annotations(raw)
            except Exception as exc:
                print(f"[WARN] Row {row_idx} ({pdb_name}): failed to parse annotations: {exc}")
                continue

            if not ranges:
                continue

            key = normalize_pdb_name(pdb_name)
            if key in by_pdb:
                print(f"[WARN] Duplicate normalized pdb_filename '{key}' in CSV; keeping first entry.")
                continue
            by_pdb[key] = ranges
    return by_pdb


def parse_resseq(line: str) -> int | None:
    # PDB residue sequence number field is columns 23-26 (1-based).
    field = line[22:26].strip() if len(line) >= 26 else ""
    if not field:
        return None
    try:
        return int(field)
    except ValueError:
        return None


def lines_for_range(lines: Iterable[str], start: int, stop: int) -> List[str]:
    out: List[str] = []
    for line in lines:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        resseq = parse_resseq(line)
        if resseq is None:
            continue
        if start <= resseq <= stop:
            out.append(line)
    return out


def split_one_pdb(
    pdb_path: Path,
    ranges: List[DomainRange],
    output_root: Path,
    overwrite: bool = False,
) -> Tuple[int, int]:
    output_root.mkdir(parents=True, exist_ok=True)
    lines = pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)

    written = 0
    skipped = 0

    for d in ranges:
        label = sanitize_label(d.label)
        annotation_dir = output_root / label
        annotation_dir.mkdir(parents=True, exist_ok=True)
        out_name = f"{pdb_path.stem}_{label}_{d.start:04d}-{d.stop:04d}.pdb"
        out_path = annotation_dir / out_name

        if out_path.exists() and not overwrite:
            skipped += 1
            continue

        subset = lines_for_range(lines, d.start, d.stop)
        if not subset:
            print(f"[WARN] {pdb_path.name} {d.label} ({d.start}-{d.stop}): no matching residues.")
            continue

        with out_path.open("w", encoding="utf-8", newline="") as f:
            f.writelines(subset)
            f.write("END\n")
        written += 1

    return written, skipped


def main() -> None:
    ap = argparse.ArgumentParser(
        description=(
            "Split PDB files into domain fragments using residue ranges from "
            "fragment_domain_annotations_parsed in a CSV."
        )
    )
    ap.add_argument("pdb_dir", type=Path, help="Folder containing source .pdb files.")
    ap.add_argument(
        "--csv",
        type=Path,
        default=Path("fragments_for_splitting_COREONLY.csv"),
        help="CSV file with pdb_filename and fragment_domain_annotations_parsed columns.",
    )
    ap.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output root folder. Default: <pdb_dir>/split_by_annotations",
    )
    ap.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing output files.",
    )
    args = ap.parse_args()

    pdb_dir = args.pdb_dir.resolve()
    csv_path = args.csv.resolve()
    output_root = (args.output_dir.resolve() if args.output_dir else (pdb_dir / "split_by_annotations"))

    if not pdb_dir.is_dir():
        raise SystemExit(f"PDB dir not found: {pdb_dir}")
    if not csv_path.is_file():
        raise SystemExit(f"CSV not found: {csv_path}")

    by_pdb = load_annotations(csv_path)
    if not by_pdb:
        raise SystemExit("No usable annotation rows found in CSV.")

    pdb_files = sorted(pdb_dir.glob("*.pdb"))
    if not pdb_files:
        raise SystemExit(f"No .pdb files found in {pdb_dir}")

    print(f"Loaded annotations for {len(by_pdb)} pdb filenames from {csv_path}")
    print(f"Scanning {len(pdb_files)} PDB files in {pdb_dir}")

    matched_files = 0
    total_written = 0
    total_skipped = 0

    for pdb_path in pdb_files:
        ranges = by_pdb.get(normalize_pdb_name(pdb_path.name))
        if not ranges:
            print(f"[SKIP] No annotation row for {pdb_path.name}")
            continue

        matched_files += 1
        per_pdb_out = output_root / pdb_path.stem
        written, skipped = split_one_pdb(
            pdb_path=pdb_path,
            ranges=ranges,
            output_root=output_root,
            overwrite=args.overwrite,
        )
        total_written += written
        total_skipped += skipped
        print(f"[OK] {pdb_path.name}: wrote {written}, skipped-existing {skipped}")

    print(
        "Done. "
        f"Matched files: {matched_files}; outputs written: {total_written}; "
        f"skipped-existing: {total_skipped}"
    )


if __name__ == "__main__":
    main()
