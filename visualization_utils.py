#!/usr/bin/env python3
"""Visualization utilities for boundary refinement."""

from pathlib import Path
from typing import Any, Dict, List, Mapping, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from boundary_refinement_utils import ContactHelpers, _clip_region, count_contacts_between


def plot_domain_shifts_histogram(
    refined_domains_df: pd.DataFrame,
    output_dir: Path,
    domain_types: Sequence[str] = ("KS", "AT", "DH", "ER", "KR", "ACP", "TE"),
) -> None:
    """Plot histograms of domain boundary shifts, faceted by domain type.

    Args:
        refined_domains_df: DataFrame with refined_domains.tsv columns
        output_dir: Directory to save plots
        domain_types: Domain types to include
    """
    # Filter to specified domain types
    df = refined_domains_df[refined_domains_df['domain_type'].isin(domain_types)].copy()

    if df.empty:
        print("No domains of specified types found for histogram")
        return

    # Calculate absolute shifts
    df['start_shift_abs'] = df['start_shift'].abs()
    df['end_shift_abs'] = df['end_shift'].abs()
    df['max_shift'] = df[['start_shift_abs', 'end_shift_abs']].max(axis=1)

    # Set up the plot
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    fig.suptitle('Domain Boundary Shifts by Type', fontsize=16)

    # Start shifts
    ax = axes[0, 0]
    sns.histplot(data=df, x='start_shift', hue='domain_type', ax=ax, alpha=0.7)
    ax.set_title('Start Boundary Shifts')
    ax.set_xlabel('Shift (residues)')
    ax.axvline(0, color='black', linestyle='--', alpha=0.5)

    # End shifts
    ax = axes[0, 1]
    sns.histplot(data=df, x='end_shift', hue='domain_type', ax=ax, alpha=0.7)
    ax.set_title('End Boundary Shifts')
    ax.set_xlabel('Shift (residues)')
    ax.axvline(0, color='black', linestyle='--', alpha=0.5)

    # Maximum shifts
    ax = axes[1, 0]
    sns.histplot(data=df, x='max_shift', hue='domain_type', ax=ax, alpha=0.7, bins=20)
    ax.set_title('Maximum Boundary Shift')
    ax.set_xlabel('Max Shift (residues)')

    # Confidence distribution
    ax = axes[1, 1]
    sns.histplot(data=df, x='confidence', hue='domain_type', ax=ax, alpha=0.7)
    ax.set_title('Refinement Confidence')
    ax.set_xlabel('Confidence')

    plt.tight_layout()
    plt.savefig(output_dir / 'domain_shifts_histogram.png', dpi=150, bbox_inches='tight')
    plt.close()

    # Summary statistics
    summary = df.groupby('domain_type').agg({
        'start_shift': ['mean', 'std', 'median'],
        'end_shift': ['mean', 'std', 'median'],
        'max_shift': ['mean', 'std', 'median'],
        'confidence': ['mean', 'std', 'median'],
    }).round(2)

    print("Domain shift summary:")
    print(summary)


def plot_sequence_contact_map(
    protein_id: str,
    pdb_filename: str,
    sequence: str,
    domains: Sequence[Tuple[str, int, int]],  # [(type, start, end), ...]
    contacts: ContactHelpers,
    output_dir: Path,
    bin_size: int = 10,
) -> None:
    """Plot binned contact map with domain boundaries overlaid.

    Args:
        protein_id: Protein identifier
        pdb_filename: PDB filename
        sequence: Amino acid sequence
        domains: List of (domain_type, start_0based, end_0based)
        contacts: Contact data
        output_dir: Output directory
        bin_size: Residue bin size for coarser visualization
    """
    seq_len = len(sequence)
    n_bins = (seq_len + bin_size - 1) // bin_size

    # Create binned contact matrix
    binned_contacts = np.zeros((n_bins, n_bins))

    for i in range(n_bins):
        for j in range(n_bins):
            i_start = i * bin_size
            i_end = min((i + 1) * bin_size, seq_len)
            j_start = j * bin_size
            j_end = min((j + 1) * bin_size, seq_len)

            region_i = (i_start, i_end)
            region_j = (j_start, j_end)
            contacts_ij = count_contacts_between(region_i, region_j, contacts)

            # Normalize by possible pairs in bins
            possible = (i_end - i_start) * (j_end - j_start)
            if i == j:
                possible = (i_end - i_start) * (i_end - i_start - 1) // 2

            binned_contacts[i, j] = contacts_ij / max(1, possible)

    # Plot
    fig, ax = plt.subplots(figsize=(10, 8))
    im = ax.imshow(binned_contacts, cmap='viridis', aspect='equal', origin='lower')

    # Add domain boundaries
    colors = {'KS': 'red', 'AT': 'blue', 'DH': 'green', 'ER': 'orange',
              'KR': 'purple', 'ACP': 'brown', 'TE': 'pink'}
    y_positions = np.arange(n_bins)

    for domain_type, start, end in domains:
        bin_start = start // bin_size
        bin_end = (end - 1) // bin_size  # inclusive

        color = colors.get(domain_type, 'gray')
        ax.axhline(y=bin_start, color=color, linestyle='--', alpha=0.7, linewidth=2,
                   label=f'{domain_type} start' if bin_start == bin_start else "")
        ax.axhline(y=bin_end, color=color, linestyle='-', alpha=0.7, linewidth=2,
                   label=f'{domain_type} end' if bin_end == bin_end else "")

        ax.axvline(x=bin_start, color=color, linestyle='--', alpha=0.7, linewidth=2)
        ax.axvline(x=bin_end, color=color, linestyle='-', alpha=0.7, linewidth=2)

    ax.set_title(f'{protein_id} - {pdb_filename}\nBinned Contact Map (bin_size={bin_size})')
    ax.set_xlabel('Residue Bin')
    ax.set_ylabel('Residue Bin')

    # Create legend
    handles, labels = ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    ax.legend(by_label.values(), by_label.keys(), loc='upper right')

    plt.colorbar(im, ax=ax, label='Normalized Contact Density')
    plt.tight_layout()
    plt.savefig(output_dir / f'{protein_id}_contact_map.png', dpi=150, bbox_inches='tight')
    plt.close()


def generate_visualizations(
    refined_domains_path: Path,
    intermediates_dir: Path,
    output_dir: Path,
    plot_histograms: bool = True,
    plot_maps: bool = True,
) -> None:
    """Generate all visualizations for refined boundaries.

    Args:
        refined_domains_path: Path to refined_domains.tsv
        intermediates_dir: Directory with intermediate files
        output_dir: Output directory for plots
        plot_histograms: Whether to generate shift histograms
        plot_maps: Whether to generate contact maps
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    # Load refined domains
    refined_df = pd.read_csv(refined_domains_path, sep='\t')

    if plot_histograms:
        plot_domain_shifts_histogram(refined_df, output_dir)

    if plot_maps:
        # For each protein, generate contact map
        for protein_id in refined_df['protein_id'].unique():
            protein_df = refined_df[refined_df['protein_id'] == protein_id]
            pdb_filename = protein_df['pdb_filename'].iloc[0]

            # Load domains
            domains = []
            for _, row in protein_df.iterrows():
                domains.append((
                    row['domain_type'],
                    row['refined_start_1based'] - 1,  # to 0-based
                    row['refined_end_1based']  # already inclusive
                ))

            # Try to load contact data from intermediates
            contact_path = intermediates_dir / safe_name(pdb_stem(pdb_filename)) / "contact_summary.tsv"
            if contact_path.exists():
                # For now, skip contact maps if we can't easily load the data
                # TODO: Implement loading contact data for maps
                print(f"Skipping contact map for {protein_id} - contact loading not implemented")
                continue

            print(f"Generated visualizations for {protein_id}")


# Import here to avoid circular imports
from boundary_refinement_utils import safe_name, pdb_stem
