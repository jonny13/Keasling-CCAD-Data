#!/usr/bin/env python3
"""Plot publication-style contact maps for bad antiSMASH boundary examples."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Sequence, Tuple

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from boundary_refinement_utils import build_contact_helpers, load_contacts, pdb_stem, safe_name


DOMAIN_COLORS = {
    "KS": "#d55e00",
    "AT": "#0072b2",
    "DH": "#009e73",
    "ER": "#e69f00",
    "KR": "#cc79a7",
    "ACP": "#8c564b",
    "TE": "#56b4e9",
}
OTHER_DOMAIN_COLOR = "#7f7f7f"
INTRA_DOMAIN_COLOR = "#1b9e77"
INTER_DOMAIN_COLOR = "#d73027"
POTENTIAL_INTRA_DOMAIN_COLOR = "#2b6cb0"


def read_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_int(row: Mapping[str, Any], key: str, default: int = 0) -> int:
    try:
        value = row.get(key, "")
        return default if value in ("", None) else int(float(value))
    except Exception:
        return default


def parse_float(row: Mapping[str, Any], key: str, default: float = 0.0) -> float:
    try:
        value = row.get(key, "")
        return default if value in ("", None) else float(value)
    except Exception:
        return default


def load_antismash_domains(path: Path) -> Dict[str, List[Dict[str, Any]]]:
    domains_by_pdb: Dict[str, List[Dict[str, Any]]] = {}
    for row in read_tsv(path):
        pdb_filename = str(row["pdb_filename"])
        domain = {
            "domain_index": parse_int(row, "domain_index"),
            "domain_type": row.get("domain_type", ""),
            "start0": parse_int(row, "antismash_start_1based") - 1,
            "end0": parse_int(row, "antismash_end_1based"),
            "refined_start0": parse_int(row, "refined_start_1based") - 1,
            "refined_end0": parse_int(row, "refined_end_1based"),
        }
        domains_by_pdb.setdefault(pdb_filename, []).append(domain)
    for domains in domains_by_pdb.values():
        domains.sort(key=lambda item: (item["start0"], item["end0"], item["domain_index"]))
    return domains_by_pdb


def mirrored_points(pairs: Iterable[Tuple[int, int]]) -> Tuple[List[int], List[int]]:
    xs: List[int] = []
    ys: List[int] = []
    for left, right in pairs:
        xs.extend([left + 1, right + 1])
        ys.extend([right + 1, left + 1])
    return xs, ys


def domain_for_residue(residue: int, domains: Sequence[Mapping[str, Any]]) -> int | None:
    for domain in domains:
        if int(domain["start0"]) <= residue < int(domain["end0"]):
            return int(domain["domain_index"])
    return None


def classify_contacts(
    contacts: Iterable[Tuple[int, int]],
    domains: Sequence[Mapping[str, Any]],
) -> Tuple[List[Tuple[int, int]], List[Tuple[int, int]], List[Tuple[int, int]]]:
    intra_domain: List[Tuple[int, int]] = []
    inter_domain: List[Tuple[int, int]] = []
    potential_domain: List[Tuple[int, int]] = []
    for left, right in contacts:
        left_domain = domain_for_residue(left, domains)
        right_domain = domain_for_residue(right, domains)
        if left_domain is not None and left_domain == right_domain:
            intra_domain.append((left, right))
        else:
            inter_domain.append((left, right))
    return intra_domain, inter_domain, potential_domain


def add_domain_blocks(ax: Any, domains: Sequence[Mapping[str, Any]], target_index: int) -> None:
    for domain in domains:
        start = int(domain["start0"]) + 1
        end = int(domain["end0"])
        width = max(1, end - start + 1)
        domain_type = str(domain["domain_type"])
        color = DOMAIN_COLORS.get(domain_type, OTHER_DOMAIN_COLOR)
        is_target = int(domain["domain_index"]) == target_index
        ax.add_patch(
            Rectangle(
                (start, start),
                width,
                width,
                facecolor=color,
                edgecolor="none",
                linewidth=0.0,
                alpha= 0.08,
                zorder=0,
            )
        )
        ax.text(
            start + width / 2,
            start + width / 2,
            domain_type,
            color=color,
            fontsize=8,
            ha="center",
            va="center",
            alpha=0.75,
            zorder=1,
        )


def make_legend(domains: Sequence[Mapping[str, Any]]) -> List[Any]:
    handles: List[Any] = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=INTRA_DOMAIN_COLOR, markersize=6, label="Intra-domain contacts"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=INTER_DOMAIN_COLOR, markersize=6, label="Inter-domain contacts"),
    ]
    seen = set()
    for domain in domains:
        domain_type = str(domain["domain_type"])
        if domain_type in seen:
            continue
        seen.add(domain_type)
        handles.append(
            Patch(
                facecolor=DOMAIN_COLORS.get(domain_type, OTHER_DOMAIN_COLOR),
                edgecolor="none",
                alpha=0.18,
                label=f"{domain_type} antiSMASH annotation",
            )
        )
    return handles


def plot_example(
    bad_row: Mapping[str, str],
    domains_by_pdb: Mapping[str, List[Dict[str, Any]]],
    contact_dir: Path,
    output_dir: Path,
    dpi: int,
) -> Path:
    pdb_filename = str(bad_row["pdb_filename"])
    protein_id = str(bad_row["protein_id"])
    domain_index = parse_int(bad_row, "domain_index")
    domain_type = str(bad_row.get("domain_type", "domain"))
    sequence_length = parse_int(bad_row, "sequence_length")

    contact_path = contact_dir / f"{pdb_stem(pdb_filename)}_contacts.csv"
    contact_data = load_contacts(contact_path, sequence_length)
    helpers = build_contact_helpers(contact_data, sequence_length)
    domains = domains_by_pdb.get(pdb_filename, [])
    intra_domain, inter_domain, potential_domain = classify_contacts(helpers.contacts, domains)

    fig, ax = plt.subplots(figsize=(8.2, 7.5))
    add_domain_blocks(ax, domains, domain_index)

    for pairs, color, size, alpha, zorder in (
        (inter_domain, INTER_DOMAIN_COLOR, 1.8, 0.34, 3),
        (intra_domain, INTRA_DOMAIN_COLOR, 2.2, 0.45, 4),
        (potential_domain, POTENTIAL_INTRA_DOMAIN_COLOR, 2.2, 0.45, 5),
    ):
        xs, ys = mirrored_points(pairs)
        if xs:
            ax.scatter(xs, ys, s=size, c=color, alpha=alpha, linewidths=0, rasterized=True, zorder=zorder)

    outside_drop = parse_float(bad_row, "outside_density_drop")
    modularity_gain = parse_float(bad_row, "modularity_gain")
    ax.set_xlabel("Residue index")
    ax.set_ylabel("Residue index")
    ax.set_xlim(1, sequence_length)
    ax.set_ylim(1, sequence_length)
    ax.set_aspect("equal", adjustable="box")
    ax.grid(False)
    ax.text(
        0.02,
        0.98,
        f"Outside-density drop: {outside_drop:.4f}\nModularity gain: {modularity_gain:.2f}",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=8.5,
        bbox={"facecolor": "white", "edgecolor": "#cccccc", "alpha": 0.88, "boxstyle": "round,pad=0.25"},
    )
    ax.legend(
        handles=make_legend(domains),
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        frameon=True,
        fontsize=8,
        title=None,
        title_fontsize=9,
    )
    fig.tight_layout()

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / f"{safe_name(protein_id)}_domain{domain_index}_{safe_name(domain_type)}_bad_boundary_contact_map.png"
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return out_path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bad_examples", type=Path, default=Path("refined_boundary_output/bad_antismash_boundary_examples.tsv"))
    parser.add_argument("--refined_domains", type=Path, default=Path("refined_boundary_output/refined_domains.tsv"), help="TSV containing antiSMASH and refined coordinates; antiSMASH coordinates are used for plotted domains.")
    parser.add_argument("--contact_dir", type=Path, default=Path("contact_lists_any_atom_5A"))
    parser.add_argument("--output_dir", type=Path, default=Path("refined_boundary_output/plots/bad_boundary_examples"))
    parser.add_argument("--top", type=int, default=5)
    parser.add_argument("--dpi", type=int, default=300)
    return parser

def classify_contacts_new(
    contacts: Iterable[Tuple[int, int]],
    anti_start: int,
    anti_end: int,
    refined_start: int,
    refined_end: int,
) -> Tuple[
    List[Tuple[int, int]],
    List[Tuple[int, int]],
    List[Tuple[int, int]],
]:

    """
    Classify contacts relative to one domain.

    Parameters
    ----------
    contacts:
        Iterable of (left, right) residue pairs
        using 0-based coordinates.

    anti_start, anti_end:
        antiSMASH domain boundaries
        [start, end)

    refined_start, refined_end:
        SCoRD refined boundaries
        [start, end)

    Returns
    -------
    intra_domain:
        Contacts already intra-domain under antiSMASH.

    inter_domain:
        Contacts outside BOTH antiSMASH and refined domains.

    potential_domain:
        Contacts that become intra-domain after SCoRD refinement.
    """

    intra_domain: List[Tuple[int, int]] = []

    inter_domain: List[Tuple[int, int]] = []

    potential_domain: List[Tuple[int, int]] = []

    for left, right in contacts:

        # ----------------------------------------------------
        # antiSMASH intra-domain
        # ----------------------------------------------------

        anti_intra = (
            anti_start <= left < anti_end
            and anti_start <= right < anti_end
        )

        # ----------------------------------------------------
        # refined intra-domain
        # ----------------------------------------------------

        refined_intra = (
            refined_start <= left < refined_end
            and refined_start <= right < refined_end
        )

        # ----------------------------------------------------
        # classify
        # ----------------------------------------------------

        if anti_intra:

            intra_domain.append((left, right))

        elif refined_intra:

            # not intra before
            # but intra after refinement

            potential_domain.append((left, right))

        else:

            inter_domain.append((left, right))

    return (
        intra_domain,
        inter_domain,
        potential_domain,
    )


def load_secondary_structure_window(
    pdb_filename: str,
    window_start: int,
    window_end: int,
) -> str:
    """Return one secondary-structure code per residue in [window_start, window_end)."""
    ss_path = (
        Path("refined_boundary_output/intermediates")
        / pdb_stem(pdb_filename)
        / "secondary_structure.tsv"
    )
    window_length = max(0, window_end - window_start)
    if window_length == 0 or not ss_path.exists():
        return ""

    start_1based = window_start + 1
    end_1based = window_end
    ss_codes = ["L"] * window_length

    for row in read_tsv(ss_path):
        residue_index = parse_int(row, "residue_index_1based", default=-1)
        if start_1based <= residue_index <= end_1based:
            ss_codes[residue_index - start_1based] = str(
                row.get("secondary_structure", "L") or "L"
            )[0]

    return "".join(ss_codes)


def secondary_structure_class(code: str) -> str:
    code = (code or "L")[0].upper()
    if code in {"H", "G", "I"}:
        return "helix"
    if code in {"E", "B"}:
        return "sheet"
    return "loop"


def rle_secondary_structure(ss_string: str) -> List[Tuple[str, int, int]]:
    if not ss_string:
        return []

    runs: List[Tuple[str, int, int]] = []
    current = secondary_structure_class(ss_string[0])
    start = 0

    for index, code in enumerate(ss_string[1:], start=1):
        structure_class = secondary_structure_class(code)
        if structure_class == current:
            continue
        runs.append((current, start, index - start))
        current = structure_class
        start = index

    runs.append((current, start, len(ss_string) - start))
    return runs


def add_secondary_structure_patches(
    ax: Any,
    ss_string: str,
    window_start: int,
    window_end: int,
) -> None:
    """Draw RLE secondary-structure patches just above the x-axis."""
    from matplotlib.patches import Polygon

    window_length = window_end - window_start
    if not ss_string or len(ss_string) != window_length:
        return

    min_run_length = window_length / 50.0
    y0 = 0.018
    height = 0.028
    transform = ax.get_xaxis_transform()
    colors = {
        "loop": "#8a8f98",
        "helix": "#2f80ed",
        "sheet": "#f2a900",
    }

    baseline = Rectangle(
        (window_start + 0.5, y0 + height * 0.42),
        window_length,
        height * 0.16,
        facecolor=colors["loop"],
        edgecolor="none",
        alpha=1,
        transform=transform,
    )
    baseline.set_clip_on(False)
    baseline.set_zorder(8)
    ax.add_patch(baseline)

    for structure_class, offset, run_length in rle_secondary_structure(ss_string):
        if run_length <= min_run_length:
            continue

        x0 = window_start + 0.5 + offset
        x1 = x0 + run_length
        color = colors[structure_class]

        if structure_class == "sheet" and run_length > 2:
            arrow_width = min(run_length * 0.35, max(1.5, window_length * 0.018))
            points = [
                (x0, y0),
                (x1 - arrow_width, y0),
                (x1, y0 + height / 2.0),
                (x1 - arrow_width, y0 + height),
                (x0, y0 + height),
            ]
            patch = Polygon(points, closed=True, facecolor=color, edgecolor="none", alpha=0.92, transform=transform)
        elif structure_class == "loop":
            patch = Rectangle(
                (x0, y0 + height * 0.42),
                run_length,
                height * 0.16,
                facecolor=color,
                edgecolor="none",
                alpha=1,
                transform=transform,
            )
        else:
            patch = Rectangle(
                (x0, y0),
                run_length,
                height,
                facecolor=color,
                edgecolor="none",
                alpha=1,
                transform=transform,
            )

        patch.set_clip_on(False)
        patch.set_zorder(9)
        ax.add_patch(patch)

def plot_example_new(
    bad_row: Mapping[str, str],
    domains_by_pdb: Mapping[str, List[Dict[str, Any]]],
    contact_dir: Path,
    output_dir: Path,
    dpi: int,
) -> Path:
    pdb_filename = str(bad_row["pdb_filename"])
    protein_id = str(bad_row["protein_id"])
    domain_index = parse_int(bad_row, "domain_index")
    domain_type = str(bad_row.get("domain_type", "domain"))
    sequence_length = parse_int(bad_row, "sequence_length")

    contact_path = contact_dir / f"{pdb_stem(pdb_filename)}_contacts.csv"
    contact_data = load_contacts(contact_path, sequence_length)
    helpers = build_contact_helpers(contact_data, sequence_length)
    domains = domains_by_pdb.get(pdb_filename, [])


    target_domain = None

    for domain in domains:
        if (
            int(domain["domain_index"]) == domain_index
            and str(domain["domain_type"]) == domain_type
        ):
            target_domain = domain
            break

    if target_domain is None:
        raise ValueError(
            f"Could not find domain {domain_index} in {protein_id}"
        )
    # antiSMASH coordinates
    anti_start = int(target_domain["start0"])
    anti_end = int(target_domain["end0"])

    # refined coordinates
    refined_start = int(target_domain["refined_start0"])
    refined_end = int(target_domain["refined_end0"])

    # --------------------------------------------------------
    # Local plotting window
    # --------------------------------------------------------

    window_start = max(0, anti_start - 100)
    window_end = min(sequence_length, anti_end + 100)
    print(f"Plotting {protein_id} domain {domain_index} ({domain_type}) with antiSMASH boundaries [{target_domain['start0']}, {target_domain['end0']}) and refined boundaries [{target_domain['refined_start0']}, {target_domain['refined_end0']}) and plotting window [{window_start}, {window_end}) and sequence length {sequence_length}")

    # keep only local contacts
    local_contacts = [
        (i, j)
        for i, j in helpers.contacts
        if (
            window_start <= i < window_end
            and window_start <= j < window_end
        )
    ]
    intra_domain, inter_domain, potential_domain = classify_contacts_new(local_contacts, anti_start, anti_end, refined_start, refined_end)

    # --------------------------------------------------------
    # Plot
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(6.8, 6.4))

    xs, ys = mirrored_points(local_contacts)

    ax.scatter(
        xs,
        ys,
        s=2.0,
        c="black",
        alpha=0.40,
        linewidths=0,
        rasterized=True,
    )
    for pairs, color, size, alpha, zorder in (
        (inter_domain, INTER_DOMAIN_COLOR, 3.6, 0.34, 3),
        (intra_domain, INTRA_DOMAIN_COLOR, 4.4, 0.45, 4),
        (potential_domain, POTENTIAL_INTRA_DOMAIN_COLOR, 4.4, 0.45, 5)
    ):
        xs, ys = mirrored_points(pairs)
        if xs:
            ax.scatter(xs, ys, s=size, c=color, alpha=alpha, linewidths=0, rasterized=True, zorder=zorder)


    # --------------------------------------------------------
    # antiSMASH boundaries (RED dashed)
    # --------------------------------------------------------

    anti_lines = [
        anti_start + 1,
        anti_end,
    ]

    for pos in anti_lines:

        ax.axvline(
            pos,
            color="red",
            linestyle="--",
            linewidth=1.8,
            alpha=0.45,
            zorder=5,
        )

        ax.axhline(
            pos,
            color="red",
            linestyle="--",
            linewidth=1.8,
            alpha=0.45,
            zorder=5,
        )

    # --------------------------------------------------------
    # SCoRD refined boundaries (GREEN dashed)
    # --------------------------------------------------------

    refined_lines = [
        refined_start + 1,
        refined_end,
    ]

    for pos in refined_lines:

        ax.axvline(
            pos,
            color="#00aa55",
            linestyle="--",
            linewidth=1.8,
            alpha=0.45,
            zorder=6,
        )

        ax.axhline(
            pos,
            color="#00aa55",
            linestyle="--",
            linewidth=1.8,
            alpha=0.45,
            zorder=6,
        )

    # --------------------------------------------------------
    # Axes
    # --------------------------------------------------------

    ax.set_xlim(window_start + 0.5, window_end + 0.5)
    ax.set_ylim(window_start + 0.5, window_end + 0.5)

    ax.set_aspect("equal", adjustable="box")

    ax.set_xlabel("Residue index")
    ax.set_ylabel("Residue index")

    ss_string = load_secondary_structure_window(
        pdb_filename,
        window_start,
        window_end,
    )
    add_secondary_structure_patches(
        ax,
        ss_string,
        window_start,
        window_end,
    )

    # --------------------------------------------------------
    # Legend
    # --------------------------------------------------------

    legend_handles = [

        Line2D(
            [0],
            [0],
            color="red",
            linestyle="--",
            linewidth=2,
            label="antiSMASH boundaries",
        ),

        Line2D(
            [0],
            [0],
            color="#00aa55",
            linestyle="--",
            linewidth=2,
            label="SCoRD boundaries",
        ),
    ]

    fig.tight_layout()

    # --------------------------------------------------------
    # Output
    # --------------------------------------------------------

    output_dir.mkdir(parents=True, exist_ok=True)

    out_path = (
        output_dir
        / f"{safe_name(protein_id)}_new_domain_refinement.png"
    )

    fig.savefig(
        out_path,
        dpi=dpi,
        bbox_inches="tight",
    )

    plt.close(fig)

    return out_path

def main() -> int:
    args = build_parser().parse_args()
    bad_rows = read_tsv(args.bad_examples)[: args.top]
    domains_by_pdb = load_antismash_domains(args.refined_domains)
    outputs = [
        plot_example_new(row, domains_by_pdb, args.contact_dir, args.output_dir, args.dpi)
        for row in bad_rows
    ]
    print("Wrote bad-boundary contact maps using new plotting function:")
    for path in outputs:
        print(f"  {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
