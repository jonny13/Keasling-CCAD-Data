#!/usr/bin/env python3
"""Find examples where antiSMASH domain boundaries look structurally poor.

The script consumes per-domain refinement outputs and ranks domains where the
refined interval improves structural isolation compared with the original
antiSMASH interval. It is intentionally transparent: every reported score is
made from columns already written to boundary_refinement_diagnostics.tsv.
"""

from __future__ import annotations

import argparse
import ast
import csv
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional


EPSILON = 1e-9


def read_table(path: Path, delimiter: Optional[str] = None) -> List[Dict[str, str]]:
    if delimiter is None:
        delimiter = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def parse_float(row: Mapping[str, str], key: str, default: float = 0.0) -> float:
    try:
        value = row.get(key, "")
        return default if value in ("", None) else float(value)
    except Exception:
        return default


def parse_int(row: Mapping[str, str], key: str, default: int = 0) -> int:
    try:
        value = row.get(key, "")
        return default if value in ("", None) else int(float(value))
    except Exception:
        return default


def normalize_pdb_name(value: str) -> str:
    text = str(value or "").strip()
    if not text:
        return ""
    return Path(text if text.lower().endswith(".pdb") else f"{text}.pdb").name


def load_sequences(path: Optional[Path]) -> Dict[str, str]:
    if path is None or not path.exists():
        return {}
    rows = read_table(path)
    sequences: Dict[str, str] = {}
    for row in rows:
        pdb_filename = normalize_pdb_name(row.get("pdb_filename", ""))
        sequence = row.get("Sequence") or row.get("sequence") or row.get("fragment_sequence") or ""
        sequence = "".join(str(sequence).split())
        if pdb_filename and sequence:
            sequences[pdb_filename] = sequence
    return sequences


def load_annotations(path: Optional[Path]) -> Dict[str, List[Mapping[str, Any]]]:
    if path is None or not path.exists():
        return {}
    rows = read_table(path)
    annotations: Dict[str, List[Mapping[str, Any]]] = {}
    for row in rows:
        pdb_filename = normalize_pdb_name(row.get("pdb_filename", ""))
        raw = row.get("fragment_domain_annotations_parsed", "")
        if not pdb_filename or not raw:
            continue
        try:
            parsed = ast.literal_eval(raw)
        except Exception:
            continue
        if isinstance(parsed, list):
            annotations[pdb_filename] = [item for item in parsed if isinstance(item, Mapping)]
    return annotations


def sequence_window(sequence: str, start_1: int, end_1: int, padding: int) -> str:
    if not sequence:
        return ""
    start = max(0, start_1 - 1 - padding)
    end = min(len(sequence), end_1 + padding)
    return sequence[start:end]


def raw_antismash_annotation(
    annotations: Mapping[str, List[Mapping[str, Any]]],
    pdb_filename: str,
    domain_index: int,
) -> str:
    items = annotations.get(pdb_filename, [])
    if domain_index < 0 or domain_index >= len(items):
        return ""
    item = items[domain_index]
    domain_type = item.get("type") or item.get("domain_type") or item.get("name") or ""
    start = item.get("start") or item.get("from") or item.get("begin") or ""
    end = item.get("stop") or item.get("end") or item.get("to") or ""
    return f"{domain_type}:{start}-{end}"


def bad_boundary_score(row: Mapping[str, str]) -> float:
    original_intra = parse_float(row, "original_intra_domain_density")
    refined_intra = parse_float(row, "refined_intra_domain_density")
    original_outside = parse_float(row, "original_domain_to_outside_density")
    refined_outside = parse_float(row, "refined_domain_to_outside_density")
    original_modularity = parse_float(row, "original_contact_modularity")
    refined_modularity = parse_float(row, "refined_contact_modularity")
    original_valley = parse_float(row, "original_outside_edge_valley_score")
    refined_valley = parse_float(row, "refined_outside_edge_valley_score")
    original_ss = parse_float(row, "original_secondary_structure_edge_penalty")
    refined_ss = parse_float(row, "refined_secondary_structure_edge_penalty")
    distance = parse_float(row, "distance_from_antismash")
    confidence = parse_float(row, "confidence")

    outside_drop = max(0.0, original_outside - refined_outside)
    relative_outside_drop = outside_drop / max(original_outside, EPSILON)
    modularity_gain = max(0.0, refined_modularity - original_modularity)
    intra_gain = max(0.0, refined_intra - original_intra) / max(original_intra, EPSILON)
    valley_gain = max(0.0, refined_valley - original_valley)
    ss_improvement = max(0.0, original_ss - refined_ss)

    # A bad antiSMASH example should both look bad originally and improve after
    # refinement. The distance term gives a small boost to meaningful shifts.
    return (
        2.0 * relative_outside_drop
        + 1.0 * modularity_gain
        + 0.5 * intra_gain
        + 0.5 * valley_gain
        + 1.0 * ss_improvement
        + 0.02 * distance
        + 0.5 * confidence
    )


def add_derived_fields(
    rows: Iterable[Mapping[str, str]],
    sequences: Mapping[str, str],
    annotations: Mapping[str, List[Mapping[str, Any]]],
    padding: int,
) -> List[Dict[str, Any]]:
    ranked: List[Dict[str, Any]] = []
    for row in rows:
        original_start = parse_int(row, "original_start_1based")
        original_end = parse_int(row, "original_end_1based")
        refined_start = parse_int(row, "refined_start_1based")
        refined_end = parse_int(row, "refined_end_1based")
        pdb_filename = normalize_pdb_name(row.get("pdb_filename", ""))
        domain_index = parse_int(row, "domain_index", -1)
        sequence = sequences.get(pdb_filename, "")

        result: Dict[str, Any] = dict(row)
        result["bad_boundary_score"] = bad_boundary_score(row)
        result["outside_density_drop"] = (
            parse_float(row, "original_domain_to_outside_density")
            - parse_float(row, "refined_domain_to_outside_density")
        )
        result["modularity_gain"] = (
            parse_float(row, "refined_contact_modularity")
            - parse_float(row, "original_contact_modularity")
        )
        result["intra_density_gain"] = (
            parse_float(row, "refined_intra_domain_density")
            - parse_float(row, "original_intra_domain_density")
        )
        result["ss_penalty_drop"] = (
            parse_float(row, "original_secondary_structure_edge_penalty")
            - parse_float(row, "refined_secondary_structure_edge_penalty")
        )
        result["boundary_shift"] = abs(refined_start - original_start) + abs(refined_end - original_end)
        result["sequence_length"] = len(sequence)
        result["original_sequence_window"] = sequence_window(sequence, original_start, original_end, padding)
        result["refined_sequence_window"] = sequence_window(sequence, refined_start, refined_end, padding)
        result["raw_antismash_annotation"] = raw_antismash_annotation(annotations, pdb_filename, domain_index)
        ranked.append(result)
    ranked.sort(key=lambda item: item["bad_boundary_score"], reverse=True)
    return ranked


def write_ranked(path: Path, rows: List[Mapping[str, Any]]) -> None:
    fields = [
        "bad_boundary_score",
        "protein_id",
        "pdb_filename",
        "domain_index",
        "domain_type",
        "raw_antismash_annotation",
        "original_start_1based",
        "original_end_1based",
        "refined_start_1based",
        "refined_end_1based",
        "boundary_shift",
        "original_intra_domain_density",
        "refined_intra_domain_density",
        "intra_density_gain",
        "original_domain_to_outside_density",
        "refined_domain_to_outside_density",
        "outside_density_drop",
        "original_contact_modularity",
        "refined_contact_modularity",
        "modularity_gain",
        "original_secondary_structure_edge_penalty",
        "refined_secondary_structure_edge_penalty",
        "ss_penalty_drop",
        "confidence",
        "sequence_length",
        "original_sequence_window",
        "refined_sequence_window",
        "flags",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def print_top(rows: List[Mapping[str, Any]], limit: int) -> None:
    for rank, row in enumerate(rows[:limit], start=1):
        print(f"#{rank}: {row.get('protein_id')} domain {row.get('domain_index')} {row.get('domain_type')}")
        print(f"  bad_boundary_score: {float(row['bad_boundary_score']):.3f}")
        print(
            "  antiSMASH -> refined: "
            f"{row.get('original_start_1based')}-{row.get('original_end_1based')} -> "
            f"{row.get('refined_start_1based')}-{row.get('refined_end_1based')} "
            f"(shift {row.get('boundary_shift')})"
        )
        print(
            "  outside density: "
            f"{float(row['original_domain_to_outside_density']):.5f} -> "
            f"{float(row['refined_domain_to_outside_density']):.5f} "
            f"(drop {float(row['outside_density_drop']):.5f})"
        )
        print(
            "  modularity: "
            f"{float(row['original_contact_modularity']):.3f} -> "
            f"{float(row['refined_contact_modularity']):.3f} "
            f"(gain {float(row['modularity_gain']):.3f})"
        )
        print(f"  raw annotation: {row.get('raw_antismash_annotation')}")
        window = str(row.get("refined_sequence_window", ""))
        if window:
            preview = window[:120] + ("..." if len(window) > 120 else "")
            print(f"  refined sequence window: {preview}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output_dir", type=Path, default=Path("refined_boundary_output"))
    parser.add_argument("--input_dataframe", type=Path, default=Path("data/boundary_processing_seqs_sample.csv"))
    parser.add_argument("--top", type=int, default=10)
    parser.add_argument("--sequence_padding", type=int, default=15)
    parser.add_argument("--write_tsv", type=Path, default=None)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    diagnostics_path = args.output_dir / "boundary_refinement_diagnostics.tsv"
    if not diagnostics_path.exists():
        raise SystemExit(f"Missing diagnostics file: {diagnostics_path}")

    diagnostics = read_table(diagnostics_path, delimiter="\t")
    sequences = load_sequences(args.input_dataframe)
    annotations = load_annotations(args.input_dataframe)
    ranked = add_derived_fields(diagnostics, sequences, annotations, args.sequence_padding)

    if args.write_tsv is not None:
        write_ranked(args.write_tsv, ranked)
    print_top(ranked, args.top)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
