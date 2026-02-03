#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable, Set, Dict


def top_level_name(base_dir: Path, work_dir: Path) -> str:
    rel = work_dir.relative_to(base_dir)
    return rel.parts[0] if rel.parts else ""


def iter_pdb_dirs(base_dir: Path, max_depth: int) -> Iterable[Path]:
    """
    Yield directories (unique) that contain at least one *.pdb file,
    searching for PDB files up to max_depth below base_dir.
    Example: max_depth=3 covers base_dir/*/*/*/*.pdb.
    """
    base_parts = len(base_dir.resolve().parts)
    seen: Set[Path] = set()

    for pdb in base_dir.rglob("*.pdb"):
        # Enforce depth for the *file's parent directory*
        parent = pdb.parent.resolve()
        depth = len(parent.parts) - base_parts
        if 1 <= depth <= max_depth:
            if parent not in seen:
                seen.add(parent)
                yield parent


def detect_chains_in_dir(work_dir: Path, sample_files: int = 10, max_lines: int = 5000) -> Set[str]:
    """
    Detect chain IDs by sampling up to sample_files PDBs and reading up to max_lines lines each.
    Uses fixed-column PDB chain ID position (column 22 in 1-based indexing => index 21 in Python).
    Looks at ATOM and HETATM records.
    """
    chains: Set[str] = set()
    pdbs = sorted(work_dir.glob("*.pdb"))
    for pdb in pdbs[:sample_files]:
        try:
            with pdb.open("r", errors="ignore") as f:
                for i, line in enumerate(f, start=1):
                    if i > max_lines:
                        break
                    if line.startswith(("ATOM", "HETATM")) and len(line) >= 22:
                        c = line[21]  # 0-based index 21 == column 22
                        if c not in (" ", "\r", "\n", "\t"):
                            chains.add(c)
        except OSError as e:
            print(f"[WARN] Could not read {pdb}: {e}")
    return chains


def split_one_dir(work_dir: Path, chains: Set[str], write_done_marker: bool = True) -> None:
    pdbs = sorted(work_dir.glob("*.pdb"))
    if not pdbs:
        print(f"[{work_dir}] No PDB files; skipping.")
        return

    if not chains:
        print(f"[{work_dir}] No chains detected; skipping.")
        return

    print(f"[{work_dir}] Chains: {' '.join(sorted(chains))} | PDBs: {len(pdbs)}")

    for chain in sorted(chains):
        chain_dir = work_dir / f"chain-{chain}"
        chain_dir.mkdir(parents=True, exist_ok=True)

        for pdb in pdbs:
            out_path = chain_dir / f"{pdb.stem}_{chain}.pdb"

            wrote_any = False
            try:
                with pdb.open("r", errors="ignore") as fin, out_path.open("w") as fout:
                    for line in fin:
                        if line.startswith(("ATOM", "HETATM")) and len(line) >= 22 and line[21] == chain:
                            fout.write(line)
                            wrote_any = True
                    if wrote_any:
                        fout.write("END\n")
            except OSError as e:
                print(f"[WARN] I/O error on {pdb}: {e}")
                # if we couldn't write, best effort cleanup
                try:
                    if out_path.exists():
                        out_path.unlink()
                except OSError:
                    pass
                continue

            # Remove empty outputs (no matching records)
            if not wrote_any:
                try:
                    out_path.unlink(missing_ok=True)
                except OSError:
                    pass

    if write_done_marker:
        (work_dir / ".split_done").write_text("ok\n")


def main() -> None:
    ap = argparse.ArgumentParser(description="Split PDBs by chain preserving directory structure.")
    ap.add_argument("base_dir", type=Path, help="Base directory containing nested folders with PDBs.")
    ap.add_argument("--max-depth", type=int, default=3,
                    help="Max depth below base_dir to search for PDB-containing directories. "
                         "Example path base/folder/sub/another/*.pdb => depth 3.")
    ap.add_argument("--exclude-top", action="append", default=["AT"],
                    help="Exclude by top-level folder name under base_dir (repeatable). Default: AT")
    ap.add_argument("--exclude-top-suffix", default="L",
                    help="Exclude top-level folders ending with this suffix. Default: L")
    ap.add_argument("--sample-files", type=int, default=10, help="PDB files sampled per directory to detect chains.")
    ap.add_argument("--max-lines", type=int, default=5000, help="Max lines read per sampled PDB when detecting chains.")
    ap.add_argument("--force", action="store_true",
                    help="Ignore .split_done and re-run splitting.")
    ap.add_argument("--no-done-marker", action="store_true",
                    help="Do not write .split_done marker.")
    args = ap.parse_args()

    base_dir = args.base_dir.resolve()
    if not base_dir.is_dir():
        raise SystemExit(f"Base dir not found: {base_dir}")

    work_dirs = sorted(iter_pdb_dirs(base_dir, args.max_depth))
    print(f"Found {len(work_dirs)} PDB-containing directories (max-depth={args.max_depth}) under {base_dir}")

    for d in work_dirs:
        top = top_level_name(base_dir, d)
        if top in set(args.exclude_top):
            continue
        if args.exclude_top_suffix and top.endswith(args.exclude_top_suffix):
            continue

        done = d / ".split_done"
        if done.exists() and not args.force:
            print(f"[{d}] .split_done present; skipping. (use --force to re-run)")
            continue

        chains = detect_chains_in_dir(d, sample_files=args.sample_files, max_lines=args.max_lines)
        split_one_dir(d, chains, write_done_marker=not args.no_done_marker)


if __name__ == "__main__":
    main()