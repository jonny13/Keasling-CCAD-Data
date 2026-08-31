#!/usr/bin/env python3
"""Prepare the lean SCoRD input table from an upstream CCAD fragment table."""

from __future__ import annotations

import argparse
import ast
from pathlib import Path
from typing import Any, Iterable, List, Mapping

import pandas as pd


REQUIRED_OUTPUT_COLUMNS = [
    "fragment_domain_annotations_parsed",
    "fragment_sequence",
    "pdb_filename",
]


def parse_literal_if_needed(value: Any) -> Any:
    if isinstance(value, str):
        text = value.strip()
        if not text:
            return value
        try:
            return ast.literal_eval(text)
        except Exception:
            return value
    return value


def normalize_pdb_filename(value: Any) -> str:
    text = str(value or "").strip()
    if not text:
        return text
    if "model_" not in text and "model" in text:
        text = text.replace("model", "model_")
    return Path(text).name


def explode_pdb_filenames(df: pd.DataFrame) -> pd.DataFrame:
    """Convert a `pdb_filenames` list column into one `pdb_filename` per row."""

    if "pdb_filename" in df.columns:
        df = df.copy()
        df["pdb_filename"] = df["pdb_filename"].map(normalize_pdb_filename)
        return df

    if "pdb_filenames" not in df.columns:
        raise ValueError("Input must contain either `pdb_filename` or `pdb_filenames`.")

    df = df.copy()
    df["pdb_filenames"] = df["pdb_filenames"].map(parse_literal_if_needed)
    df = df.explode("pdb_filenames", ignore_index=True)
    df = df.rename(columns={"pdb_filenames": "pdb_filename"})
    df["pdb_filename"] = df["pdb_filename"].map(normalize_pdb_filename)
    return df


def parse_domains(value: Any) -> List[Mapping[str, Any]]:
    if pd.isna(value):
        return []
    parsed = parse_literal_if_needed(value)
    if not isinstance(parsed, list):
        return []
    return [item for item in parsed if isinstance(item, Mapping)]


def remove_linker_domains(value: Any, linker_suffix: str = "L") -> str:
    domains = parse_domains(value)
    kept = [
        dict(domain)
        for domain in domains
        if not str(domain.get("type") or domain.get("domain_type") or "").endswith(linker_suffix)
    ]
    return str(kept)


def require_columns(df: pd.DataFrame, columns: Iterable[str]) -> None:
    missing = [column for column in columns if column not in df.columns]
    if missing:
        raise ValueError(f"Input is missing required columns: {', '.join(missing)}")


def build_scord_input_table(
    input_csv: Path,
    drop_linker_suffix: str = "L",
) -> pd.DataFrame:
    df = pd.read_csv(input_csv)
    df = explode_pdb_filenames(df)
    require_columns(df, REQUIRED_OUTPUT_COLUMNS)

    out = df[REQUIRED_OUTPUT_COLUMNS].copy()
    if drop_linker_suffix:
        out["fragment_domain_annotations_parsed"] = out["fragment_domain_annotations_parsed"].map(
            lambda value: remove_linker_domains(value, drop_linker_suffix)
        )
    return out


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input_csv",
        type=Path,
        default=Path("data/fragments_for_splitting_COREONLY.csv"),
        help="Upstream CSV with fragment sequence, annotations, and PDB filename columns.",
    )
    parser.add_argument(
        "--output_csv",
        type=Path,
        default=Path("data/boundary_processing_seqs.csv"),
        help="Lean SCoRD input CSV to write.",
    )
    parser.add_argument(
        "--sample_csv",
        type=Path,
        default=Path("data/boundary_processing_seqs_sample.csv"),
        help="Optional sampled SCoRD input CSV to write. Use an empty value to disable.",
    )
    parser.add_argument("--sample_size", type=int, default=50)
    parser.add_argument("--random_state", type=int, default=42)
    parser.add_argument(
        "--drop_linker_suffix",
        default="L",
        help="Drop domains whose type ends with this suffix. Use an empty value to keep all domains.",
    )
    return parser


def main() -> int:
    args = build_parser().parse_args()
    output_df = build_scord_input_table(args.input_csv, args.drop_linker_suffix)

    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    output_df.to_csv(args.output_csv, index=False)
    print(f"Wrote {len(output_df)} rows to {args.output_csv}")

    if args.sample_csv:
        sample_size = min(args.sample_size, len(output_df))
        sample_df = output_df.sample(sample_size, random_state=args.random_state) if sample_size else output_df
        args.sample_csv.parent.mkdir(parents=True, exist_ok=True)
        sample_df.to_csv(args.sample_csv, index=False)
        print(f"Wrote {len(sample_df)} sampled rows to {args.sample_csv}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
