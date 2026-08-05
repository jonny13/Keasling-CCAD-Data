from __future__ import annotations

import csv
import math

import pandas as pd

from boundary_refinement_utils import (
    DomainAnnotation,
    RefinementConfig,
    build_contact_helpers,
    count_contacts_between,
    from_1based_inclusive,
    local_contact_density_vector,
    normalize_pdb_filename,
    parse_domain_annotations,
    run_refinement_dataframe,
    score_candidate_pair,
    to_1based_inclusive,
)
from per_domain_refinement import (
    PerDomainConfig,
    domain_to_outside_density,
    run_refinement_dataframe_per_domain,
    score_domain_candidate,
)


def test_normalize_pdb_filename_appends_suffix() -> None:
    assert normalize_pdb_filename("protein_001") == "protein_001.pdb"
    assert normalize_pdb_filename("protein_001.pdb") == "protein_001.pdb"


def test_parse_domain_annotations_from_list_and_string() -> None:
    raw_list = [{"type": "KS", "start": 1, "stop": 10}, {"domain_type": "AT", "start": 11, "end": 20}]
    domains = parse_domain_annotations(raw_list, sequence_length=25)
    assert [(domain.domain_type, domain.start, domain.end) for domain in domains] == [("KS", 0, 10), ("AT", 10, 20)]

    raw_string = "[{'type': 'ACP', 'start': 3, 'stop': 8}]"
    parsed = parse_domain_annotations(raw_string, sequence_length=10)
    assert [(domain.domain_type, domain.start, domain.end) for domain in parsed] == [("ACP", 2, 8)]


def test_coordinate_conversion_round_trip() -> None:
    assert from_1based_inclusive(5, 12) == (4, 12)
    assert to_1based_inclusive((4, 12)) == (5, 12)
    assert to_1based_inclusive((10, 10)) == (11, 10)


def test_count_contacts_between_regions() -> None:
    contacts = {(0, 1), (1, 5), (2, 6), (7, 8)}
    assert count_contacts_between((0, 3), (5, 7), contacts) == 2
    assert count_contacts_between((0, 3), (0, 3), contacts) == 1

    helpers = build_contact_helpers(contacts, sequence_length=10)
    assert count_contacts_between((0, 3), (5, 7), helpers) == 2
    assert count_contacts_between((0, 3), (0, 3), helpers) == 1


def test_score_candidate_pair_is_finite() -> None:
    left = DomainAnnotation("KS", 0, 30)
    right = DomainAnnotation("AT", 50, 80)
    contacts = build_contact_helpers({(0, 1), (1, 2), (55, 56), (10, 60)}, sequence_length=80)
    density = local_contact_density_vector(contacts, 80, radius=2)
    ss = ["L"] * 80
    score = score_candidate_pair(
        "model_a",
        "model_a.pdb",
        0,
        1,
        left,
        right,
        eL=30,
        sR=50,
        original_eL=30,
        original_sR=50,
        contacts=contacts,
        ss=ss,
        density_vector=density,
        config=RefinementConfig(min_domain_len=5, max_linker_len=50),
    )
    assert math.isfinite(score.total_score)
    assert score.linker_length == 20


def test_domain_to_outside_density_uses_only_flanks() -> None:
    contacts = build_contact_helpers({(1, 2), (2, 5)}, sequence_length=8)
    density = domain_to_outside_density((1, 4), sequence_length=8, contacts=contacts, flank_size=2)
    assert density == 1 / 9


def test_score_domain_candidate_is_finite() -> None:
    domain = DomainAnnotation("KS", 10, 20)
    contacts = build_contact_helpers({(12, 13), (13, 14), (14, 15), (8, 11)}, sequence_length=30)
    density = local_contact_density_vector(contacts, 30, radius=2)
    ss = ["L"] * 30
    score = score_domain_candidate(
        "model_a",
        "model_a.pdb",
        0,
        domain,
        start=11,
        end=19,
        contacts=contacts,
        ss=ss,
        density_vector=density,
        sequence_length=30,
        config=PerDomainConfig(min_domain_len=5, max_domain_len=20, flank_size=4),
    )
    assert math.isfinite(score.total_score)
    assert score.length == 8


def test_per_domain_dataframe_writes_candidate_scores(tmp_path) -> None:
    contact_dir = tmp_path / "contacts"
    output_dir = tmp_path / "out"
    pdb_dir = tmp_path / "pdbs"
    contact_dir.mkdir()
    pdb_dir.mkdir()

    with (contact_dir / "model_a_contacts.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["residue_idx_1", "residue_idx_2"])
        writer.writerows([(5, 6), (6, 7), (20, 21)])

    dataframe = pd.DataFrame(
        [
            {
                "pdb_filename": "model_a.pdb",
                "Sequence": "A" * 40,
                "fragment_domain_annotations_parsed": "[{'type': 'KS', 'start': 5, 'stop': 25}]",
            }
        ]
    )

    domain_rows, diagnostic_rows = run_refinement_dataframe_per_domain(
        dataframe,
        pdb_dir=pdb_dir,
        contact_dir=contact_dir,
        output_dir=output_dir,
        config=PerDomainConfig(search_window=1, min_domain_len=5, max_domain_len=30, flank_size=4),
    )

    assert len(domain_rows) == 1
    assert len(diagnostic_rows) == 1
    assert (output_dir / "intermediates" / "model_a" / "domain_candidate_scores.tsv").exists()


def test_same_sequence_rows_are_processed_independently(tmp_path) -> None:
    pdb_dir = tmp_path / "pdbs"
    contact_dir = tmp_path / "contacts"
    output_dir = tmp_path / "out"
    pdb_dir.mkdir()
    contact_dir.mkdir()

    for stem, pairs in {
        "model_a": [(0, 1), (5, 6), (55, 56)],
        "model_b": [(10, 11), (60, 61), (62, 63)],
    }.items():
        with (contact_dir / f"{stem}_contacts.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["residue_idx_1", "residue_idx_2"])
            writer.writerows(pairs)

    annotations = "[{'type': 'KS', 'start': 1, 'stop': 30}, {'type': 'AT', 'start': 51, 'stop': 80}]"
    dataframe = pd.DataFrame(
        [
            {"pdb_filename": "model_a.pdb", "Sequence": "A" * 80, "fragment_domain_annotations_parsed": annotations},
            {"pdb_filename": "model_b.pdb", "Sequence": "A" * 80, "fragment_domain_annotations_parsed": annotations},
        ]
    )

    domain_rows, diagnostic_rows = run_refinement_dataframe(
        dataframe,
        pdb_dir=pdb_dir,
        contact_dir=contact_dir,
        output_dir=output_dir,
        config=RefinementConfig(search_window=1, min_domain_len=5, max_linker_len=80),
    )

    assert {row["pdb_filename"] for row in domain_rows} == {"model_a.pdb", "model_b.pdb"}
    assert {row["pdb_filename"] for row in diagnostic_rows} == {"model_a.pdb", "model_b.pdb"}
    assert (output_dir / "intermediates" / "model_a" / "candidate_edge_scores.tsv").exists()
    assert (output_dir / "intermediates" / "model_b" / "candidate_edge_scores.tsv").exists()
