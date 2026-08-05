#!/usr/bin/env python3
"""
Compute and compare pairwise CA distance matrices from PDB files.
Compares the first (alphabetically) PDB in the folder against all others.
Saves .npz files containing distance matrices and pLDDT scores.

Usage:
    python pdb_distance_matrix.py --pdb_folder <path> --output_folder <path>
"""

import os
import argparse
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import pdist, squareform


def parse_args():
    parser = argparse.ArgumentParser(description="Compute CA distance matrices from PDB files.")
    parser.add_argument(
        "--pdb_folder",
        required=True,
        help="Path to folder containing .pdb files"
    )
    parser.add_argument(
        "--output_folder",
        required=True,
        help="Path to output folder for .npz files"
    )
    return parser.parse_args()


def coordinate_plddt_extractor(pdb_file, parser):
    structure = parser.get_structure("model", pdb_file)
    model = next(structure.get_models())
    coords = []
    plddt = []
    for chain in model:
        for residue in chain:
            if "CA" in residue:
                atom = residue["CA"]
                coords.append(atom.coord)
                plddt.append(atom.bfactor)
    return np.array(coords), np.array(plddt)


def compute_distance_matrix(coords):
    # FIX 2: Guard against empty coordinate arrays. scipy's squareform(pdist(...))
    # returns shape (1, 1) instead of (0, 0) for a 0-row input, which silently
    # produces a malformed matrix. Return an explicit (0, 0) array instead.
    if len(coords) == 0:
        return np.empty((0, 0), dtype=np.float64)
    return squareform(pdist(coords))


def main():
    args = parse_args()
    os.makedirs(args.output_folder, exist_ok=True)

    pdb_parser = PDBParser(QUIET=True)

    pdb_files = sorted([f for f in os.listdir(args.pdb_folder) if f.endswith(".pdb")])

    if not pdb_files:
        print(f"No .pdb files found in: {args.pdb_folder}")
        return

    ref_file = os.path.join(args.pdb_folder, pdb_files[0])
    ref_coords, ref_plddt = coordinate_plddt_extractor(ref_file, pdb_parser)

    if len(ref_coords) == 0:
        print(f"[skip] Reference file has no CA atoms: {pdb_files[0]}")
        return

    ref_matrix = compute_distance_matrix(ref_coords)
    ref_base = pdb_files[0].replace(".pdb", "")

    # FIX 1: Use consistent key names (ref_matrix / ref_plddt) for the reference
    # file so all NPZ files in the output folder share the same schema. Previously
    # the reference used distance_matrix/plddt while comparisons used
    # ref_matrix/target_matrix/ref_plddt/target_plddt, forcing downstream code to
    # branch on file type. Now every file uses the ref_* prefix for the reference
    # structure's data, and comparison files additionally carry target_* keys.
    np.savez(
        os.path.join(args.output_folder, f"{ref_base}_matrix.npz"),
        ref_matrix=ref_matrix,
        ref_plddt=ref_plddt,
    )
    print(f"Saved reference matrix for: {pdb_files[0]}")

    for pdb in pdb_files[1:]:
        path = os.path.join(args.pdb_folder, pdb)
        coords, plddt = coordinate_plddt_extractor(path, pdb_parser)

        if len(coords) == 0:
            print(f"[skip] No CA atoms found in: {pdb}")
            continue

        dist_matrix = compute_distance_matrix(coords)
        target_base = pdb.replace(".pdb", "")

        np.savez(
            os.path.join(args.output_folder, f"{ref_base}_vs_{target_base}.npz"),
            ref_matrix=ref_matrix,
            target_matrix=dist_matrix,
            ref_plddt=ref_plddt,
            target_plddt=plddt,
        )
        print(f"Saved comparison matrix: {ref_base} vs {target_base}")


if __name__ == "__main__":
    main()