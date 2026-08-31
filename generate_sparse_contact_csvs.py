#!/usr/bin/env python3
"""Generate sparse residue contact CSVs for SCoRD from PDB files."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from Bio.PDB import NeighborSearch, PDBParser, is_aa


def normalize_pdb_filename(value: Any) -> str:
    return Path(str(value or "").strip()).name


def collect_residues(pdb_path: Path) -> List[Dict[str, Any]]:
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("structure", pdb_path)
    residues: List[Dict[str, Any]] = []

    for model in structure:
        for chain in model:
            chain_residues = [residue for residue in chain if is_aa(residue, standard=True)]
            for seq_idx, residue in enumerate(chain_residues, start=1):
                atoms = list(residue.get_atoms())
                if not atoms:
                    continue
                residues.append(
                    {
                        "chain_id": chain.id,
                        "seq_idx": seq_idx,
                        "resseq": residue.id[1],
                        "icode": residue.id[2].strip() if residue.id[2] != " " else "",
                        "resname": residue.resname,
                        "residue_obj": residue,
                        "atoms": atoms,
                    }
                )
        break

    return residues


def build_sparse_contact_list(
    pdb_path: Path,
    distance_cutoff: float = 5.0,
    seq_sep: int = 5,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Build same-chain, any-atom sparse residue contacts."""

    residues = collect_residues(pdb_path)
    residue_df = pd.DataFrame(
        {
            "residue_idx": range(len(residues)),
            "chain_id": [residue["chain_id"] for residue in residues],
            "seq_idx": [residue["seq_idx"] for residue in residues],
            "resseq": [residue["resseq"] for residue in residues],
            "icode": [residue["icode"] for residue in residues],
            "resname": [residue["resname"] for residue in residues],
        }
    )

    if not residues:
        return pd.DataFrame(columns=["residue_idx_1", "residue_idx_2"]), residue_df

    all_atoms = [atom for residue in residues for atom in residue["atoms"]]
    neighbor_search = NeighborSearch(all_atoms)
    residue_key_to_idx = {
        (residue["chain_id"], id(residue["residue_obj"])): index
        for index, residue in enumerate(residues)
    }

    contact_pairs = set()
    for i, residue in enumerate(residues):
        for atom in residue["atoms"]:
            for other in neighbor_search.search(atom.coord, distance_cutoff, level="R"):
                j = residue_key_to_idx.get((residue["chain_id"], id(other)))
                if j is None or j == i:
                    continue
                other_residue = residues[j]
                if other_residue["chain_id"] != residue["chain_id"]:
                    continue
                if abs(other_residue["seq_idx"] - residue["seq_idx"]) <= seq_sep:
                    continue
                contact_pairs.add((min(i, j), max(i, j)))

    contact_df = pd.DataFrame(sorted(contact_pairs), columns=["residue_idx_1", "residue_idx_2"])
    return contact_df, residue_df


def per_residue_contact_density(contact_df: pd.DataFrame, residue_df: pd.DataFrame) -> Tuple[float, str]:
    if residue_df.empty:
        return np.nan, json.dumps([])
    if contact_df.empty:
        per_residue = pd.Series(0.0, index=residue_df["residue_idx"])
    else:
        counts = pd.concat(
            [
                contact_df["residue_idx_1"].value_counts(),
                contact_df["residue_idx_2"].value_counts(),
            ]
        ).groupby(level=0).sum()
        per_residue = counts.reindex(residue_df["residue_idx"], fill_value=0).astype(float)
    return float(per_residue.mean()), json.dumps(per_residue.tolist())


def write_sparse_contacts(
    pdb_filename: str,
    pdb_dir: Path,
    contact_dir: Path,
    distance_cutoff: float,
    seq_sep: int,
    skip_existing: bool,
) -> Dict[str, Any]:
    pdb_filename = normalize_pdb_filename(pdb_filename)
    pdb_path = pdb_dir / pdb_filename
    stem = Path(pdb_filename).stem
    contact_path = contact_dir / f"{stem}_contacts.csv"
    residue_path = contact_dir / f"{stem}_residues.csv"

    if skip_existing and contact_path.exists() and residue_path.exists():
        contact_df = pd.read_csv(contact_path)
        residue_df = pd.read_csv(residue_path)
        mean_density, per_residue_json = per_residue_contact_density(contact_df, residue_df)
        return {
            "pdb_filename": pdb_filename,
            "status": "skipped_existing",
            "num_contacts_any_atom_5A": int(len(contact_df)),
            "mean_contact_density_any_atom_5A": mean_density,
            "contact_list_file_any_atom_5A": str(contact_path),
            "contact_residue_index_file": str(residue_path),
            "contact_density_per_residue_any_atom_5A": per_residue_json,
        }

    if not pdb_path.exists():
        return {"pdb_filename": pdb_filename, "status": "missing_pdb"}

    contact_df, residue_df = build_sparse_contact_list(pdb_path, distance_cutoff, seq_sep)
    contact_dir.mkdir(parents=True, exist_ok=True)
    contact_df.to_csv(contact_path, index=False)
    residue_df.to_csv(residue_path, index=False)
    mean_density, per_residue_json = per_residue_contact_density(contact_df, residue_df)
    return {
        "pdb_filename": pdb_filename,
        "status": "written",
        "num_contacts_any_atom_5A": int(len(contact_df)),
        "mean_contact_density_any_atom_5A": mean_density,
        "contact_list_file_any_atom_5A": str(contact_path),
        "contact_residue_index_file": str(residue_path),
        "contact_density_per_residue_any_atom_5A": per_residue_json,
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input_dataframe",
        type=Path,
        default=Path("data/boundary_processing_seqs.csv"),
        help="CSV/TSV containing a `pdb_filename` column.",
    )
    parser.add_argument("--pdb_dir", type=Path, default=Path("extracted_pdb_files"))
    parser.add_argument("--contact_dir", type=Path, default=Path("contact_lists_any_atom_5A"))
    parser.add_argument("--distance_cutoff", type=float, default=5.0)
    parser.add_argument("--seq_sep", type=int, default=5)
    parser.add_argument("--metadata_csv", type=Path, default=Path("data/contact_generation_metadata.csv"))
    parser.add_argument("--skip_existing", action="store_true")
    parser.add_argument("--limit", type=int, default=None, help="Optional row limit for smoke tests.")
    return parser


def load_dataframe(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in {".tsv", ".tab"} else ","
    return pd.read_csv(path, sep=sep)


def main() -> int:
    args = build_parser().parse_args()
    dataframe = load_dataframe(args.input_dataframe)
    if "pdb_filename" not in dataframe.columns:
        raise SystemExit("Input dataframe must contain a `pdb_filename` column.")

    pdb_filenames = dataframe["pdb_filename"].dropna().map(normalize_pdb_filename).drop_duplicates()
    if args.limit is not None:
        pdb_filenames = pdb_filenames.head(args.limit)

    rows = []
    total = len(pdb_filenames)
    for index, pdb_filename in enumerate(pdb_filenames, start=1):
        row = write_sparse_contacts(
            pdb_filename=pdb_filename,
            pdb_dir=args.pdb_dir,
            contact_dir=args.contact_dir,
            distance_cutoff=args.distance_cutoff,
            seq_sep=args.seq_sep,
            skip_existing=args.skip_existing,
        )
        rows.append(row)
        if index % 100 == 0 or index == total:
            print(f"Processed {index}/{total} PDBs")

    metadata = pd.DataFrame(rows)
    if args.metadata_csv:
        args.metadata_csv.parent.mkdir(parents=True, exist_ok=True)
        metadata.to_csv(args.metadata_csv, index=False)
        print(f"Wrote metadata to {args.metadata_csv}")

    status_counts = metadata["status"].value_counts(dropna=False).to_dict() if not metadata.empty else {}
    print(f"Status counts: {status_counts}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
