#!/usr/bin/env python3
"""Per-domain boundary refinement utilities.

This module implements a per-domain scoring model for boundary refinement,
optimizing each domain's [start, end) interval independently using flanking
context for outside metrics.
"""

from __future__ import annotations
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

from boundary_refinement_utils import (
    DomainAnnotation,
    ContactData,
    ContactHelpers,
    RefinementConfig,
    EPSILON,
    SS_WEIGHTS,
    _region_len,
    _clip_region,
    count_contacts_between,
    _possible_contact_pairs,
    normalized_contact_density,
    secondary_structure_penalty,
    linker_quality_score,
    valley_score,
    local_contact_density_vector,
    compute_secondary_structure,
    load_contacts,
    build_contact_helpers,
    parse_domain_annotations,
    log_message,
    mark_flag,
    safe_name,
    normalize_pdb_filename,
    pdb_stem,
    resolve_existing_path,
    load_input_dataframe,
    log_contact_modularity,
    to_1based_inclusive,
    from_1based_inclusive,
    edge_end_to_1based,
    edge_start_to_1based,
    plot_contact_map,
    write_intermediates,
    make_domain_output_rows,
    make_diagnostic_rows,
    _empty_contact_data,
)


@dataclass
class PerDomainConfig:
    """Configuration for per-domain boundary search and scoring."""

    search_window: int = 30
    min_domain_len: int = 40
    max_domain_len: int = 500  # New: maximum domain length
    flank_size: int = 20  # Residues on each side for outside metrics
    allow_overlap: bool = False
    ss_radius: int = 2
    density_radius: int = 5
    valley_flank: int = 10
    w_intra_density: float = 8.0
    w_modularity: float = 8.0
    w_flanking_linker: float = 1.2
    w_outside_valley: float = 2.7
    w_outside_density: float = 36.0
    w_ss: float = 0.8
    w_distance: float = 0.03
    w_length: float = 0.5
    make_plots: bool = False
    verbose: bool = False


@dataclass
class DomainCandidateScore:
    """Scores for one candidate domain interval [start, end)."""

    protein_id: str
    pdb_filename: str
    domain_index: int
    domain_type: str
    start: int
    end: int
    original_start: int
    original_end: int
    intra_domain_density: float
    domain_to_outside_density: float
    contact_modularity: float
    flanking_linker_quality: float
    outside_edge_valley_score: float
    secondary_structure_edge_penalty: float
    distance_from_antismash: float
    domain_length_penalty: float
    total_score: float
    flags: Tuple[str, ...] = field(default_factory=tuple)

    @property
    def length(self) -> int:
        return max(0, self.end - self.start)


@dataclass
class DomainRefinementResult:
    """Refinement result for one domain."""

    domain_index: int
    selected: DomainCandidateScore
    candidates: List[DomainCandidateScore]
    confidence: float
    original_metrics: Dict[str, float]
    refined_metrics: Dict[str, float]
    flags: List[str]


def compute_intra_domain_density(domain_region: Tuple[int, int], contacts: Any) -> float:
    """Compute intra-domain contact density.

    High values indicate tightly connected domains.
    """
    return normalized_contact_density(domain_region, domain_region, contacts)


def compute_domain_to_outside_density(
    domain_region: Tuple[int, int],
    sequence_length: int,
    contacts: Any,
    flank_size: int = 20,
) -> float:
    """Compute contact density from domain to flanking outside regions.

    Low values indicate good separation from surroundings.
    """
    s, e = domain_region
    left_flank = (max(0, s - flank_size), s)
    right_flank = (e, min(sequence_length, e + flank_size))
    total_contacts = (
        count_contacts_between(domain_region, left_flank, contacts)
        + count_contacts_between(domain_region, right_flank, contacts)
    )
    total_possible = (
        _possible_contact_pairs(domain_region, left_flank)
        + _possible_contact_pairs(domain_region, right_flank)
    )
    if total_possible <= 0:
        return 0.0
    return total_contacts / total_possible


domain_to_outside_density = compute_domain_to_outside_density


def compute_contact_modularity(intra_density: float, outside_density: float) -> float:
    """Compute log-scaled contact modularity.

    High values indicate domain behaves like a coherent structural module.
    """
    return log_contact_modularity(intra_density, outside_density)


def compute_flanking_linker_quality(
    domain_region: Tuple[int, int],
    sequence_length: int,
    contacts: Any,
    ss: Sequence[str],
    flank_size: int = 20,
) -> float:
    """Compute quality of flanking linker regions.

    High values indicate low-contact, loop-like flanks.
    """
    s, e = domain_region
    left_flank = (max(0, s - flank_size), s)
    right_flank = (e, min(sequence_length, e + flank_size))

    left_quality = linker_quality_score(left_flank, contacts, ss)
    right_quality = linker_quality_score(right_flank, contacts, ss)
    return (left_quality + right_quality) / 2.0


def compute_outside_edge_valley_score(
    domain_region: Tuple[int, int],
    sequence_length: int,
    density_vector: Sequence[float],
    flank_size: int = 20,
    density_radius: int = 5,
    valley_flank: int = 10,
) -> float:
    """Compute valley score near outside edges of domain.

    Rewards boundaries that sit next to low-contact linker zones.
    """
    s, e = domain_region
    left_valley_edge = max(0, s - flank_size // 2)
    right_valley_edge = min(sequence_length, e + flank_size // 2)

    left_score = valley_score(left_valley_edge, density_vector, density_radius, valley_flank)
    right_score = valley_score(right_valley_edge, density_vector, density_radius, valley_flank)
    return (left_score + right_score) / 2.0


def compute_secondary_structure_edge_penalty(
    domain_region: Tuple[int, int],
    ss: Sequence[str],
    ss_radius: int = 2,
) -> float:
    """Compute penalty for cutting through secondary structure at domain edges."""
    s, e = domain_region
    return (
        secondary_structure_penalty(ss, s, ss_radius) +
        secondary_structure_penalty(ss, e, ss_radius)
    ) / 2.0


def compute_distance_from_antismash(
    start: int,
    end: int,
    original_start: int,
    original_end: int,
) -> float:
    """Compute distance penalty from original antiSMASH boundaries."""
    return abs(start - original_start) + abs(end - original_end)


def compute_domain_length_penalty(
    length: int,
    min_len: int = 40,
    max_len: int = 500,
) -> float:
    """Compute penalty for domain length outside acceptable range."""
    if length < min_len:
        return float(min_len - length)
    if length > max_len:
        return float(length - max_len)
    return 0.0


def score_domain_candidate(
    protein_id: str,
    pdb_filename: str,
    domain_index: int,
    domain: DomainAnnotation,
    start: int,
    end: int,
    contacts: Any,
    ss: Sequence[str],
    density_vector: Sequence[float],
    sequence_length: int,
    config: PerDomainConfig,
) -> DomainCandidateScore:
    """Score one candidate domain interval [start, end)."""

    domain_region = (start, end)
    length = end - start

    # Skip invalid candidates
    if length < config.min_domain_len or length > config.max_domain_len:
        return DomainCandidateScore(
            protein_id=protein_id,
            pdb_filename=pdb_filename,
            domain_index=domain_index,
            domain_type=domain.domain_type,
            start=start,
            end=end,
            original_start=domain.start,
            original_end=domain.end,
            intra_domain_density=0.0,
            domain_to_outside_density=1.0,
            contact_modularity=0.0,
            flanking_linker_quality=0.0,
            outside_edge_valley_score=0.0,
            secondary_structure_edge_penalty=1.0,
            distance_from_antismash=float('inf'),
            domain_length_penalty=float(length),
            total_score=float('-inf'),
        )

    intra_density = compute_intra_domain_density(domain_region, contacts)
    outside_density = compute_domain_to_outside_density(domain_region, sequence_length, contacts, config.flank_size)
    modularity = compute_contact_modularity(intra_density, outside_density)
    linker_quality = compute_flanking_linker_quality(domain_region, sequence_length, contacts, ss, config.flank_size)
    valley = compute_outside_edge_valley_score(domain_region, sequence_length, density_vector, config.flank_size, config.density_radius, config.valley_flank)
    ss_penalty = compute_secondary_structure_edge_penalty(domain_region, ss, config.ss_radius)
    distance = compute_distance_from_antismash(start, end, domain.start, domain.end)
    length_penalty = compute_domain_length_penalty(length, config.min_domain_len, config.max_domain_len)

    total_score = (
        config.w_intra_density * intra_density
        - config.w_outside_density * outside_density
        + config.w_modularity * modularity
        + config.w_flanking_linker * linker_quality
        + config.w_outside_valley * valley
        - config.w_ss * ss_penalty
        - config.w_distance * distance
        - config.w_length * length_penalty
    )

    return DomainCandidateScore(
        protein_id=protein_id,
        pdb_filename=pdb_filename,
        domain_index=domain_index,
        domain_type=domain.domain_type,
        start=start,
        end=end,
        original_start=domain.start,
        original_end=domain.end,
        intra_domain_density=intra_density,
        domain_to_outside_density=outside_density,
        contact_modularity=modularity,
        flanking_linker_quality=linker_quality,
        outside_edge_valley_score=valley,
        secondary_structure_edge_penalty=ss_penalty,
        distance_from_antismash=distance,
        domain_length_penalty=length_penalty,
        total_score=total_score,
    )


def refine_domain(
    protein_id: str,
    pdb_filename: str,
    domain_index: int,
    domain: DomainAnnotation,
    contacts: Any,
    ss: Sequence[str],
    density_vector: Sequence[float],
    sequence_length: int,
    config: PerDomainConfig,
) -> DomainRefinementResult:
    """Refine boundaries for one domain independently."""

    original_start, original_end = domain.start, domain.end
    search_min = max(0, original_start - config.search_window)
    search_max = min(sequence_length, original_end + config.search_window)

    candidates: List[DomainCandidateScore] = []
    for s in range(search_min, original_start + config.search_window + 1):
        for e in range(original_end - config.search_window, search_max + 1):
            if s >= e or e - s < config.min_domain_len or e - s > config.max_domain_len:
                continue
            candidate = score_domain_candidate(
                protein_id, pdb_filename, domain_index, domain,
                s, e, contacts, ss, density_vector, sequence_length, config
            )
            candidates.append(candidate)

    flags: List[str] = []
    if not candidates:
        flags.append("no_valid_candidates_reverted_to_antismash")
        # Create fallback candidate with original boundaries
        selected = score_domain_candidate(
            protein_id, pdb_filename, domain_index, domain,
            original_start, original_end, contacts, ss, density_vector, sequence_length, config
        )
        candidates = [selected]
        confidence = 0.0
    else:
        candidates.sort(key=lambda c: c.total_score, reverse=True)
        selected = candidates[0]
        # Simple confidence based on score margin
        second = candidates[1] if len(candidates) > 1 else None
        if second:
            margin = selected.total_score - second.total_score
            confidence = min(1.0, margin / (abs(selected.total_score) + 1.0))
        else:
            confidence = 1.0

    # Compute metrics for original and refined
    original_metrics = {
        "intra_domain_density": compute_intra_domain_density((original_start, original_end), contacts),
        "domain_to_outside_density": compute_domain_to_outside_density((original_start, original_end), sequence_length, contacts, config.flank_size),
        "contact_modularity": compute_contact_modularity(
            compute_intra_domain_density((original_start, original_end), contacts),
            compute_domain_to_outside_density((original_start, original_end), sequence_length, contacts, config.flank_size)
        ),
        "flanking_linker_quality": compute_flanking_linker_quality((original_start, original_end), sequence_length, contacts, ss, config.flank_size),
        "outside_edge_valley_score": compute_outside_edge_valley_score((original_start, original_end), sequence_length, density_vector, config.flank_size, config.density_radius, config.valley_flank),
        "secondary_structure_edge_penalty": compute_secondary_structure_edge_penalty((original_start, original_end), ss, config.ss_radius),
        "distance_from_antismash": 0.0,
        "domain_length_penalty": compute_domain_length_penalty(original_end - original_start, config.min_domain_len, config.max_domain_len),
    }

    refined_metrics = {
        "intra_domain_density": selected.intra_domain_density,
        "domain_to_outside_density": selected.domain_to_outside_density,
        "contact_modularity": selected.contact_modularity,
        "flanking_linker_quality": selected.flanking_linker_quality,
        "outside_edge_valley_score": selected.outside_edge_valley_score,
        "secondary_structure_edge_penalty": selected.secondary_structure_edge_penalty,
        "distance_from_antismash": selected.distance_from_antismash,
        "domain_length_penalty": selected.domain_length_penalty,
    }

    return DomainRefinementResult(
        domain_index=domain_index,
        selected=selected,
        candidates=candidates,
        confidence=confidence,
        original_metrics=original_metrics,
        refined_metrics=refined_metrics,
        flags=flags,
    )


def resolve_global_domain_consistency_per_domain(
    domains: Sequence[DomainAnnotation],
    domain_results: Sequence[DomainRefinementResult],
    flags: Optional[Dict[str, Any]] = None,
    allow_overlap: bool = False,
) -> Tuple[List[Tuple[int, int]], List[List[str]], List[float]]:
    """Resolve refined domain intervals to avoid overlaps.

    For per-domain refinement, we need to ensure domains don't overlap
    by adjusting boundaries where necessary.
    """

    refined = [(result.selected.start, result.selected.end) for result in domain_results]
    domain_flags: List[List[str]] = [result.flags[:] for result in domain_results]
    confidences = [result.confidence for result in domain_results]

    if allow_overlap:
        return refined, domain_flags, confidences

    # Check for overlaps and adjust
    for i in range(len(refined) - 1):
        start_i, end_i = refined[i]
        start_j, end_j = refined[i + 1]
        if end_i > start_j:
            # Overlap detected, adjust to midpoint
            midpoint = (end_i + start_j) // 2
            refined[i] = (start_i, midpoint)
            refined[i + 1] = (midpoint, end_j)
            domain_flags[i].append("overlap_resolved_by_splitting")
            domain_flags[i + 1].append("overlap_resolved_by_splitting")
            if flags is not None:
                mark_flag(flags, "domain_overlap_resolved", f"domains_{i}_{i+1}")

    # Ensure valid intervals
    for index, (start, end) in enumerate(refined):
        if start >= end:
            refined[index] = (domains[index].start, domains[index].end)
            domain_flags[index].append("invalid_refined_domain_reverted")
            if flags is not None:
                mark_flag(flags, "invalid_refined_domain_reverted", f"domain_{index}")

    return refined, domain_flags, confidences


def refine_protein_per_domain(
    row: Mapping[str, Any],
    pdb_dir: Path,
    contact_dir: Path,
    output_dir: Path,
    config: PerDomainConfig,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Refine all domains in a protein using per-domain scoring."""

    raw_pdb = row.get("pdb_filename", "unknown.pdb")
    pdb_filename = normalize_pdb_filename(raw_pdb)
    protein_id = str(row.get("protein_id") or pdb_stem(pdb_filename))
    sequence = str(row.get("Sequence") or row.get("sequence") or row.get("fragment_sequence") or "")
    sequence = "".join(sequence.split())
    sequence_length = len(sequence)

    flags: Dict[str, Any] = {}

    raw_domains = row.get("fragment_domain_annotations_parsed", row.get("domains"))
    domains = parse_domain_annotations(raw_domains, sequence_length, flags)
    if not domains:
        mark_flag(flags, "no_domains", True)
        return [], []

    # Resolve paths
    pdb_path = resolve_existing_path(pdb_dir, pdb_filename)
    contact_path = resolve_existing_path(contact_dir, f"{pdb_stem(pdb_filename)}_contacts.csv")

    # Load structural data
    try:
        contact_data = load_contacts(contact_path, sequence_length, flags)
    except FileNotFoundError:
        contact_data = _empty_contact_data(sequence_length)
        mark_flag(flags, "missing_contact_file", True)
    except Exception as exc:
        contact_data = _empty_contact_data(sequence_length)
        mark_flag(flags, "contact_file_parse_failed", str(exc))

    contacts = build_contact_helpers(contact_data, sequence_length)

    ss = compute_secondary_structure(pdb_path, sequence_length, flags)
    density_vector = local_contact_density_vector(contacts, sequence_length, config.density_radius)

    # Refine each domain independently
    domain_results: List[DomainRefinementResult] = []
    for domain_index, domain in enumerate(domains):
        result = refine_domain(
            protein_id, pdb_filename, domain_index, domain,
            contacts, ss, density_vector, sequence_length, config
        )
        domain_results.append(result)

    # Resolve global consistency
    refined_intervals, domain_flags, confidences = resolve_global_domain_consistency_per_domain(
        domains, domain_results, flags, config.allow_overlap
    )

    # Write intermediates (adapted)
    intermediate_dir = output_dir / "intermediates"
    write_intermediates_per_domain(
        intermediate_dir, protein_id, pdb_filename, sequence,
        domains, ss, density_vector, contact_data, domain_results, flags, config
    )

    # Create output rows
    domain_rows = make_domain_output_rows_per_domain(
        protein_id, pdb_filename, domains, refined_intervals, confidences, flags, domain_flags
    )

    diagnostic_rows = make_diagnostic_rows_per_domain(
        protein_id, pdb_filename, domains, domain_results, refined_intervals, domain_flags, flags
    )

    if config.make_plots and contact_data.retained_contacts > 0:
        plot_contact_map(
            contacts,
            domains,
            refined_intervals,
            output_dir / "plots" / f"{safe_name(protein_id)}.png",
            title=protein_id,
        )

    return domain_rows, diagnostic_rows


# Placeholder functions - need to implement based on original
def write_intermediates_per_domain(
    intermediate_dir: Path,
    protein_id: str,
    pdb_filename: str,
    sequence: str,
    domains: Sequence[DomainAnnotation],
    ss: Sequence[str],
    density_vector: Sequence[float],
    contact_data: Optional[ContactData],
    domain_results: Sequence[DomainRefinementResult],
    flags: Mapping[str, Any],
    config: PerDomainConfig,
) -> None:
    """Write per-domain intermediate outputs."""
    from boundary_refinement_utils import _write_tsv

    structure_dir = intermediate_dir / safe_name(pdb_stem(pdb_filename))
    structure_dir.mkdir(parents=True, exist_ok=True)

    domain_rows = []
    for index, domain in enumerate(domains):
        start_1, end_1 = to_1based_inclusive((domain.start, domain.end))
        domain_rows.append({
            "protein_id": protein_id,
            "pdb_filename": pdb_filename,
            "domain_index": index,
            "domain_type": domain.domain_type,
            "start_0based": domain.start,
            "end_0based_exclusive": domain.end,
            "start_1based": start_1,
            "end_1based": end_1,
            "raw_start": domain.raw_start,
            "raw_end": domain.raw_end,
        })
    _write_tsv(structure_dir / "normalized_domains.tsv", domain_rows, [
        "protein_id", "pdb_filename", "domain_index", "domain_type",
        "start_0based", "end_0based_exclusive", "start_1based", "end_1based",
        "raw_start", "raw_end",
    ])

    ss_rows = []
    for index in range(max(len(sequence), len(ss))):
        ss_rows.append({
            "residue_index_1based": index + 1,
            "residue": sequence[index] if index < len(sequence) else "",
            "secondary_structure": ss[index] if index < len(ss) else "U",
        })
    _write_tsv(structure_dir / "secondary_structure.tsv", ss_rows, [
        "residue_index_1based", "residue", "secondary_structure"
    ])

    density_rows = []
    for index in range(len(sequence)):
        density_rows.append({
            "residue_index_1based": index + 1,
            "residue": sequence[index],
            "local_contact_density": density_vector[index] if index < len(density_vector) else 0.0,
            "contact_density_valley_score": valley_score(index, density_vector, config.density_radius, config.valley_flank),
        })
    _write_tsv(structure_dir / "local_contact_density.tsv", density_rows, [
        "residue_index_1based", "residue", "local_contact_density", "contact_density_valley_score"
    ])

    # Domain candidates
    candidate_rows = []
    for result in domain_results:
        for candidate in result.candidates:
            candidate_rows.append({
                "protein_id": candidate.protein_id,
                "pdb_filename": candidate.pdb_filename,
                "domain_index": candidate.domain_index,
                "domain_type": candidate.domain_type,
                "start": candidate.start,
                "end": candidate.end,
                "intra_domain_density": candidate.intra_domain_density,
                "domain_to_outside_density": candidate.domain_to_outside_density,
                "contact_modularity": candidate.contact_modularity,
                "flanking_linker_quality": candidate.flanking_linker_quality,
                "outside_edge_valley_score": candidate.outside_edge_valley_score,
                "secondary_structure_edge_penalty": candidate.secondary_structure_edge_penalty,
                "distance_from_antismash": candidate.distance_from_antismash,
                "domain_length_penalty": candidate.domain_length_penalty,
                "total_score": candidate.total_score,
                "is_selected": (candidate.start == result.selected.start and candidate.end == result.selected.end),
                "flags": ";".join(candidate.flags),
            })

    _write_tsv(structure_dir / "domain_candidate_scores.tsv", candidate_rows, [
        "protein_id", "pdb_filename", "domain_index", "domain_type", "start", "end",
        "intra_domain_density", "domain_to_outside_density", "contact_modularity",
        "flanking_linker_quality", "outside_edge_valley_score", "secondary_structure_edge_penalty",
        "distance_from_antismash", "domain_length_penalty", "total_score", "is_selected", "flags"
    ])

    if contact_data is None:
        contact_row = {
            "protein_id": protein_id,
            "pdb_filename": pdb_filename,
            "sequence_length": len(sequence),
            "total_contact_rows": 0,
            "retained_contacts": 0,
            "skipped_contacts": 0,
            "duplicate_contacts": 0,
            "coordinate_correction": "missing_contact_file",
            "residue_i_column": "",
            "residue_j_column": "",
        }
    else:
        contact_row = {
            "protein_id": protein_id,
            "pdb_filename": pdb_filename,
            "sequence_length": len(sequence),
            "total_contact_rows": contact_data.total_rows,
            "retained_contacts": contact_data.retained_contacts,
            "skipped_contacts": contact_data.skipped_contacts,
            "duplicate_contacts": contact_data.duplicate_contacts,
            "coordinate_correction": contact_data.coordinate_correction,
            "residue_i_column": contact_data.residue_i_column,
            "residue_j_column": contact_data.residue_j_column,
        }
    _write_tsv(structure_dir / "contact_summary.tsv", [contact_row], [
        "protein_id", "pdb_filename", "sequence_length", "total_contact_rows",
        "retained_contacts", "skipped_contacts", "duplicate_contacts",
        "coordinate_correction", "residue_i_column", "residue_j_column",
    ])

    # Flags
    with (structure_dir / "flags.json").open("w", encoding="utf-8") as handle:
        import json
        json.dump(dict(flags), handle, indent=2, sort_keys=True)


def make_domain_output_rows_per_domain(
    protein_id: str,
    pdb_filename: str,
    domains: Sequence[DomainAnnotation],
    refined_intervals: Sequence[Tuple[int, int]],
    domain_confidences: Sequence[float],
    global_flags: Mapping[str, Any],
    domain_flags: Sequence[Sequence[str]],
) -> List[Dict[str, Any]]:
    """Create refined_domains.tsv rows for per-domain model."""
    global_flag_text = ";".join(sorted(key for key, value in global_flags.items() if value is True))
    rows = []
    for index, domain in enumerate(domains):
        refined_start, refined_end = refined_intervals[index]
        ant_start_1, ant_end_1 = to_1based_inclusive((domain.start, domain.end))
        ref_start_1, ref_end_1 = to_1based_inclusive((refined_start, refined_end))
        start_shift = refined_start - domain.start
        end_shift = refined_end - domain.end
        confidence = domain_confidences[index]
        flags = list(domain_flags[index])
        if global_flag_text:
            flags.append(global_flag_text)

        rows.append({
            "protein_id": protein_id,
            "pdb_filename": pdb_filename,
            "domain_index": index,
            "domain_type": domain.domain_type,
            "antismash_start_1based": ant_start_1,
            "antismash_end_1based": ant_end_1,
            "refined_start_1based": ref_start_1,
            "refined_end_1based": ref_end_1,
            "start_shift": start_shift,
            "end_shift": end_shift,
            "confidence": confidence,
            "flags": ";".join(flags),
        })
    return rows


def run_refinement_dataframe_per_domain(
    dataframe,
    pdb_dir: Path,
    contact_dir: Path,
    output_dir: Path,
    config: PerDomainConfig,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Run per-domain refinement on a dataframe of proteins."""
    from boundary_refinement_utils import _write_tsv

    output_dir.mkdir(parents=True, exist_ok=True)
    all_domain_rows = []
    all_diagnostic_rows = []

    for _, row in dataframe.iterrows():
        row_mapping = row.to_dict() if hasattr(row, "to_dict") else dict(row)
        domain_rows, diagnostic_rows = refine_protein_per_domain(
            row_mapping, pdb_dir, contact_dir, output_dir, config
        )
        all_domain_rows.extend(domain_rows)
        all_diagnostic_rows.extend(diagnostic_rows)

    # Write final outputs
    _write_tsv(output_dir / "refined_domains.tsv", all_domain_rows, [
        "protein_id", "pdb_filename", "domain_index", "domain_type",
        "antismash_start_1based", "antismash_end_1based",
        "refined_start_1based", "refined_end_1based",
        "start_shift", "end_shift", "confidence", "flags"
    ])

    _write_tsv(output_dir / "boundary_refinement_diagnostics.tsv", all_diagnostic_rows, [
        "protein_id", "pdb_filename", "domain_index", "domain_type",
        "original_start_1based", "original_end_1based",
        "refined_start_1based", "refined_end_1based",
        "start_shift", "end_shift",
        "original_intra_domain_density", "refined_intra_domain_density",
        "original_domain_to_outside_density", "refined_domain_to_outside_density",
        "original_contact_modularity", "refined_contact_modularity",
        "original_flanking_linker_quality", "refined_flanking_linker_quality",
        "original_outside_edge_valley_score", "refined_outside_edge_valley_score",
        "original_secondary_structure_edge_penalty", "refined_secondary_structure_edge_penalty",
        "distance_from_antismash",
        "original_domain_length_penalty", "refined_domain_length_penalty",
        "score",
        "confidence", "flags"
    ])

    return all_domain_rows, all_diagnostic_rows


def make_diagnostic_rows_per_domain(
    protein_id: str,
    pdb_filename: str,
    domains: Sequence[DomainAnnotation],
    domain_results: Sequence[DomainRefinementResult],
    refined_intervals: Sequence[Tuple[int, int]],
    domain_flags: Sequence[Sequence[str]],
    global_flags: Mapping[str, Any],
) -> List[Dict[str, Any]]:
    """Create boundary_refinement_diagnostics.tsv rows for per-domain model."""
    rows = []
    global_flag_text = ";".join(sorted(key for key, value in global_flags.items() if value is True))
    for result in domain_results:
        domain = domains[result.domain_index]
        refined = refined_intervals[result.domain_index]
        original_start_1, original_end_1 = to_1based_inclusive((domain.start, domain.end))
        refined_start_1, refined_end_1 = to_1based_inclusive(refined)
        selected_metrics = result.refined_metrics
        flags = list(result.flags)
        flags.extend(domain_flags[result.domain_index])
        if global_flag_text:
            flags.append(global_flag_text)
        rows.append({
            "protein_id": protein_id,
            "pdb_filename": pdb_filename,
            "domain_index": result.domain_index,
            "domain_type": domain.domain_type,
            "original_start_1based": original_start_1,
            "original_end_1based": original_end_1,
            "refined_start_1based": refined_start_1,
            "refined_end_1based": refined_end_1,
            "start_shift": refined[0] - domain.start,
            "end_shift": refined[1] - domain.end,
            "original_intra_domain_density": result.original_metrics["intra_domain_density"],
            "refined_intra_domain_density": selected_metrics["intra_domain_density"],
            "original_domain_to_outside_density": result.original_metrics["domain_to_outside_density"],
            "refined_domain_to_outside_density": selected_metrics["domain_to_outside_density"],
            "original_contact_modularity": result.original_metrics["contact_modularity"],
            "refined_contact_modularity": selected_metrics["contact_modularity"],
            "original_flanking_linker_quality": result.original_metrics["flanking_linker_quality"],
            "refined_flanking_linker_quality": selected_metrics["flanking_linker_quality"],
            "original_outside_edge_valley_score": result.original_metrics["outside_edge_valley_score"],
            "refined_outside_edge_valley_score": selected_metrics["outside_edge_valley_score"],
            "original_secondary_structure_edge_penalty": result.original_metrics["secondary_structure_edge_penalty"],
            "refined_secondary_structure_edge_penalty": selected_metrics["secondary_structure_edge_penalty"],
            "distance_from_antismash": abs(refined[0] - domain.start) + abs(refined[1] - domain.end),
            "original_domain_length_penalty": result.original_metrics["domain_length_penalty"],
            "refined_domain_length_penalty": selected_metrics["domain_length_penalty"],
            "score": result.selected.total_score,
            "confidence": result.confidence,
            "flags": ";".join(flag for flag in flags if flag),
        })
    return rows
