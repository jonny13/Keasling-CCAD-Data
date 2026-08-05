#!/usr/bin/env python3
"""Command-line entrypoint for antiSMASH boundary refinement."""

from __future__ import annotations

import argparse
from pathlib import Path

from boundary_refinement_utils import (
    RefinementConfig,
    evaluate_refinements,
    load_input_dataframe,
    run_refinement_dataframe,
)
from per_domain_refinement import (
    PerDomainConfig,
    run_refinement_dataframe_per_domain,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Refine PKS/NRPS antiSMASH domain boundaries with contact maps, "
            "secondary structure, and per-domain or paired-edge scoring."
        )
    )
    parser.add_argument("--input_dataframe", type=Path, help="Input CSV, TSV, Pickle, or Parquet dataframe.")
    parser.add_argument("--pdb_dir", type=Path, default=Path("extracted_pdb_files"), help="Directory containing PDB files.")
    parser.add_argument(
        "--contact_dir",
        type=Path,
        default=Path("contact_lists_any_atom_5A"),
        help="Directory containing *_contacts.csv files.",
    )
    parser.add_argument("--output_dir", type=Path, default=Path("refined_boundary_output"), help="Output directory.")

    parser.add_argument("--model", choices=["per_domain", "pairwise"], default="per_domain", help="Scoring model.")

    parser.add_argument("--search_window", type=int, default=30, help="Residues around each antiSMASH edge to search.")
    parser.add_argument("--min_domain_len", type=int, default=40, help="Minimum allowed refined domain length.")
    parser.add_argument("--ss_radius", type=int, default=2, help="Residue radius for secondary-structure edge penalties.")
    parser.add_argument("--density_radius", type=int, default=5, help="Residue radius for local contact density smoothing.")
    parser.add_argument("--valley_flank", type=int, default=10, help="Flanking radius for contact-density valley scoring.")
    parser.add_argument("--allow_overlap", action="store_true", help="Allow refined adjacent domains to overlap.")

    parser.add_argument("--max_domain_len", type=int, default=500, help="Maximum allowed refined domain length.")
    parser.add_argument("--flank_size", type=int, default=20, help="Flanking residues for per-domain outside metrics.")

    # Per-domain weights
    parser.add_argument("--w_intra_density", type=float, default=8.0, help="Reward weight for intra-domain density.")
    parser.add_argument("--w_modularity", type=float, default=8.0, help="Reward weight for intra/outside modularity.")
    parser.add_argument("--w_flanking_linker", type=float, default=1.2, help="Reward weight for flanking linker quality.")
    parser.add_argument("--w_outside_valley", type=float, default=2.7, help="Reward weight for outside linker valley score.")
    parser.add_argument("--w_outside_density", type=float, default=36.0, help="Penalty weight for domain-to-outside density.")
    parser.add_argument("--w_ss", type=float, default=0.8, help="Penalty weight for secondary-structure edge cuts.")
    parser.add_argument("--w_distance", type=float, default=0.03, help="Penalty weight for moving away from antiSMASH.")
    parser.add_argument("--w_length", type=float, default=0.5, help="Penalty weight for domain/linker length violations.")

    parser.add_argument("--min_linker_len", type=int, default=0, help="Minimum allowed refined linker length for pairwise model.")
    parser.add_argument("--max_linker_len", type=int, default=150, help="Maximum allowed refined linker length for pairwise model.")
    parser.add_argument("--w_intra", type=float, default=5.0, help="Pairwise reward weight for intra-domain contact score.")
    parser.add_argument("--w_separation", type=float, default=10.0, help="Pairwise reward weight for intra/inter contact separation.")
    parser.add_argument("--w_linker", type=float, default=1.2, help="Pairwise reward weight for linker quality.")
    parser.add_argument("--w_valley", type=float, default=3.0, help="Pairwise reward weight for contact-density valley score.")
    parser.add_argument("--w_inter", type=float, default=100.0, help="Pairwise penalty weight for inter/linker contacts.")

    parser.add_argument("--make_plots", "--make-plots", action="store_true", help="Write contact-map PNGs and evaluation plots.")
    parser.add_argument("--plot_histograms", action="store_true", help="Generate domain shift histograms.")
    parser.add_argument("--plot_sequence_maps", action="store_true", help="Generate sequence-scale contact maps.")
    parser.add_argument("--evaluate", action="store_true", help="Write evaluation_summary.tsv after refinement.")
    parser.add_argument(
        "--evaluate_only",
        action="store_true",
        help="Only evaluate an existing output_dir; does not run refinement.",
    )
    parser.add_argument("--verbose", action="store_true", help="Print per-structure processing details.")
    return parser


def config_from_args(args: argparse.Namespace) -> RefinementConfig | PerDomainConfig:
    if args.model == "per_domain":
        return PerDomainConfig(
            search_window=args.search_window,
            min_domain_len=args.min_domain_len,
            max_domain_len=args.max_domain_len,
            flank_size=args.flank_size,
            allow_overlap=args.allow_overlap,
            ss_radius=args.ss_radius,
            density_radius=args.density_radius,
            valley_flank=args.valley_flank,
            w_intra_density=args.w_intra_density,
            w_modularity=args.w_modularity,
            w_flanking_linker=args.w_flanking_linker,
            w_outside_valley=args.w_outside_valley,
            w_outside_density=args.w_outside_density,
            w_ss=args.w_ss,
            w_distance=args.w_distance,
            w_length=args.w_length,
            make_plots=args.make_plots,
            verbose=args.verbose,
        )
    else:
        return RefinementConfig(
            search_window=args.search_window,
            min_domain_len=args.min_domain_len,
            min_linker_len=args.min_linker_len,
            max_linker_len=args.max_linker_len,
            allow_overlap=args.allow_overlap,
            ss_radius=args.ss_radius,
            density_radius=args.density_radius,
            valley_flank=args.valley_flank,
            w_intra=args.w_intra,
            w_separation=args.w_separation,
            w_linker=args.w_linker,
            w_valley=args.w_valley,
            w_inter=args.w_inter,
            w_ss=args.w_ss,
            w_distance=args.w_distance,
            w_length=args.w_length,
            make_plots=args.make_plots,
            verbose=args.verbose,
        )


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    if args.evaluate_only:
        summary = evaluate_refinements(args.output_dir, make_plots=args.make_plots, model=args.model)
        if args.verbose:
            print(f"Evaluation summary written to {args.output_dir / 'evaluation_summary.tsv'}")
            print(summary)
        return 0

    if args.input_dataframe is None:
        parser.error("--input_dataframe is required unless --evaluate_only is used")

    config = config_from_args(args)
    dataframe = load_input_dataframe(args.input_dataframe)

    if isinstance(config, PerDomainConfig):
        run_refinement_dataframe_per_domain(dataframe, args.pdb_dir, args.contact_dir, args.output_dir, config)
    else:
        run_refinement_dataframe(dataframe, args.pdb_dir, args.contact_dir, args.output_dir, config)

    # Generate visualizations if requested
    if args.plot_histograms or args.plot_sequence_maps:
        from visualization_utils import generate_visualizations
        refined_domains_path = args.output_dir / "refined_domains.tsv"
        intermediates_dir = args.output_dir / "intermediates"
        generate_visualizations(
            refined_domains_path, intermediates_dir, args.output_dir,
            plot_histograms=args.plot_histograms, plot_maps=args.plot_sequence_maps
        )

    if args.evaluate:
        summary = evaluate_refinements(args.output_dir, make_plots=args.make_plots, model=args.model)
        if args.verbose:
            print(f"Evaluation summary written to {args.output_dir / 'evaluation_summary.tsv'}")
            print(summary)

    if args.verbose:
        print(f"Final outputs written under {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
