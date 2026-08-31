#!/usr/bin/env python3
"""Utilities for linker-aware antiSMASH boundary refinement.

Coordinate convention
---------------------
All core functions use 0-based half-open residue intervals: [start, end).
Output-facing helpers convert to 1-based inclusive intervals because that is
the convention most antiSMASH/domain tables use.
"""

from __future__ import annotations

import ast
import csv
import json
import math
import os
import shutil
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

try:  # NumPy is optional but makes candidate scoring much faster.
    import numpy as np
except Exception:  # pragma: no cover - exercised only in minimal environments.
    np = None  # type: ignore[assignment]


EPSILON = 1e-9
SS_WEIGHTS = {"H": 1.0, "E": 1.0, "L": 0.15, "U": 0.35}
THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "SEC": "U",
    "PYL": "O",
}


def log_contact_modularity(intra_density: float, outside_density: float) -> float:
    """Compute contact modularity as log(1 + rho_intra) - log(1 + rho_outside)."""

    return math.log1p(max(0.0, intra_density)) - math.log1p(max(0.0, outside_density))


@dataclass(frozen=True)
class DomainAnnotation:
    """Normalized antiSMASH domain annotation.

    Inputs are raw antiSMASH-like dictionaries. Outputs use 0-based half-open
    coordinates. The raw fields are retained for reproducibility.
    Failure behavior: malformed annotations are skipped by the parser, which
    records flags for the parent structure.
    """

    domain_type: str
    start: int
    end: int
    raw_start: Optional[int] = None
    raw_end: Optional[int] = None

    @property
    def length(self) -> int:
        return max(0, self.end - self.start)


@dataclass(frozen=True)
class ContactData:
    """Parsed residue contact list.

    Residues are stored as 0-based sequence positions. The loader detects
    common 0-based and 1-based residue columns and drops contacts outside the
    supplied sequence length instead of raising.
    """

    contacts: Set[Tuple[int, int]]
    total_rows: int
    retained_contacts: int
    skipped_contacts: int
    duplicate_contacts: int
    coordinate_correction: str
    residue_i_column: str
    residue_j_column: str


@dataclass
class ContactHelpers:
    """Fast contact counting helpers.

    The sparse set is always present. If NumPy is available, a symmetric
    contact matrix and summed-area table are built so rectangular region
    contact counts are O(1). All coordinates are 0-based half-open.
    """

    contacts: Set[Tuple[int, int]]
    sequence_length: int
    degree: List[int]
    matrix: Any = None
    prefix: Any = None


@dataclass
class RefinementConfig:
    """Configuration for boundary search and transparent scoring."""

    search_window: int = 30
    min_domain_len: int = 40
    min_linker_len: int = 0
    max_linker_len: int = 150
    allow_overlap: bool = False
    ss_radius: int = 2
    density_radius: int = 5
    valley_flank: int = 10
    w_intra: float = 5.0
    w_separation: float = 10.0
    w_linker: float = 1.2
    w_valley: float = 3.0
    w_inter: float = 100.0
    w_ss: float = 0.8
    w_distance: float = 0.03
    w_length: float = 0.5
    make_plots: bool = False
    verbose: bool = False


@dataclass
class CandidateScore:
    """Scores for one candidate pair of linker-aware boundary edges.

    The left C-terminal edge and right N-terminal edge are optimized together,
    so the candidate describes a pair: left end eL and right start sR.
    Coordinates are 0-based half-open edge positions.
    """

    protein_id: str
    pdb_filename: str
    left_domain_index: int
    right_domain_index: int
    eL: int
    sR: int
    linker_length: int
    distance_penalty: float
    secondary_structure_penalty: float
    intra_contact_score: float
    inter_contact_score: float
    contact_separation_score: float
    linker_quality_score: float
    valley_score: float
    length_penalty: float
    total_score: float
    flags: Tuple[str, ...] = field(default_factory=tuple)


@dataclass
class PairRefinementResult:
    """Selected refinement result for one adjacent domain pair."""

    left_domain_index: int
    right_domain_index: int
    selected: CandidateScore
    candidates: List[CandidateScore]
    confidence: float
    original_metrics: Dict[str, float]
    refined_metrics: Dict[str, float]
    flags: List[str]


def log_message(config: RefinementConfig, message: str) -> None:
    """Print a message only when verbose logging is enabled."""

    if config.verbose:
        print(message)


def mark_flag(flags: Dict[str, Any], key: str, value: Any = True) -> None:
    """Record a structure-level warning or assumption in a JSON-safe dict."""

    if key not in flags:
        flags[key] = value
    elif flags[key] is True:
        return
    elif isinstance(flags[key], list):
        flags[key].append(value)
    else:
        flags[key] = [flags[key], value]


def safe_name(text: str) -> str:
    """Return a filesystem-safe name for per-structure intermediate folders."""

    keep = []
    for char in str(text):
        if char.isalnum() or char in ("-", "_", "."):
            keep.append(char)
        else:
            keep.append("_")
    cleaned = "".join(keep).strip("._")
    return cleaned or "structure"


def normalize_pdb_filename(name: Any) -> str:
    """Normalize a PDB filename.

    Inputs:
        name: Value from a dataframe row.
    Outputs:
        Filename with a .pdb suffix.
    Coordinate convention: not applicable.
    Failure behavior: empty values become "unknown.pdb" and are flagged by
        callers when paths cannot be resolved.
    """

    text = str(name or "").strip()
    if not text:
        return "unknown.pdb"
    if not text.lower().endswith(".pdb"):
        text = f"{text}.pdb"
    return Path(text).name


def pdb_stem(pdb_filename: str) -> str:
    """Return the filename stem after normalizing the PDB suffix."""

    return Path(normalize_pdb_filename(pdb_filename)).stem


def resolve_existing_path(directory: Path, filename: str) -> Path:
    """Resolve a path, with a case-insensitive fallback for portable matching.

    Inputs:
        directory: Directory to search.
        filename: Expected file basename.
    Outputs:
        Existing path if found, otherwise the exact requested path.
    Coordinate convention: not applicable.
    Failure behavior: no exception is raised when the file is missing.
    """

    candidate = directory / filename
    if candidate.exists():
        return candidate
    if directory.exists():
        lowered = filename.lower()
        for child in directory.iterdir():
            if child.name.lower() == lowered:
                return child
    return candidate


def load_input_dataframe(path: Path):
    """Load a CSV, TSV, pickle, or parquet dataframe.

    Inputs:
        path: Dataframe file path.
    Outputs:
        pandas.DataFrame.
    Coordinate convention: not applicable.
    Failure behavior: raises ValueError for unsupported extensions.
    """

    import pandas as pd

    suffix = path.suffix.lower()
    if suffix == ".csv":
        return pd.read_csv(path)
    if suffix in {".tsv", ".tab"}:
        return pd.read_csv(path, sep="\t")
    if suffix in {".pkl", ".pickle"}:
        return pd.read_pickle(path)
    if suffix in {".parquet", ".pq"}:
        return pd.read_parquet(path)
    raise ValueError(f"Unsupported dataframe format: {path}")


def _is_missing_value(value: Any) -> bool:
    if value is None:
        return True
    try:
        return bool(math.isnan(value))  # type: ignore[arg-type]
    except Exception:
        return False


def _parse_raw_annotations(raw_annotations: Any) -> List[Mapping[str, Any]]:
    if _is_missing_value(raw_annotations):
        return []
    if isinstance(raw_annotations, list):
        return raw_annotations
    if isinstance(raw_annotations, tuple):
        return list(raw_annotations)
    if isinstance(raw_annotations, str):
        text = raw_annotations.strip()
        if not text:
            return []
        try:
            parsed = json.loads(text)
        except json.JSONDecodeError:
            parsed = ast.literal_eval(text)
        if not isinstance(parsed, list):
            raise ValueError("annotation value is not a list")
        return parsed
    raise ValueError(f"unsupported annotation value type: {type(raw_annotations)!r}")


def _raw_interval_from_item(item: Mapping[str, Any], index: int) -> Tuple[str, int, int]:
    domain_type = (
        item.get("domain_type")
        or item.get("type")
        or item.get("label")
        or item.get("name")
        or f"domain_{index + 1}"
    )
    start_value = item.get("start")
    end_value = item.get("end", item.get("stop"))
    if start_value is None or end_value is None:
        raise ValueError(f"annotation item {index + 1} is missing start/end")
    return str(domain_type), int(start_value), int(end_value)


def _infer_annotation_coordinate_mode(raw_intervals: Sequence[Tuple[str, int, int]]) -> str:
    starts = [start for _, start, _ in raw_intervals]
    ends = [end for _, _, end in raw_intervals]
    if not starts:
        return "unknown"

    sorted_intervals = sorted(raw_intervals, key=lambda item: (item[1], item[2]))
    inclusive_adjacencies = 0
    half_open_adjacencies = 0
    for (_, _, prev_end), (_, next_start, _) in zip(sorted_intervals, sorted_intervals[1:]):
        if prev_end + 1 == next_start:
            inclusive_adjacencies += 1
        if prev_end == next_start:
            half_open_adjacencies += 1

    if min(starts) == 0:
        if half_open_adjacencies >= inclusive_adjacencies:
            return "0_based_half_open"
        return "0_based_inclusive"

    # antiSMASH-style annotations are most commonly 1-based inclusive. Only
    # prefer half-open when the raw boundaries strongly show that pattern.
    if half_open_adjacencies > inclusive_adjacencies:
        return "1_based_half_open"
    return "1_based_inclusive"


def _convert_interval(start: int, end: int, mode: str) -> Tuple[int, int]:
    if mode == "1_based_inclusive":
        return start - 1, end
    if mode == "1_based_half_open":
        return start - 1, end - 1
    if mode == "0_based_inclusive":
        return start, end + 1
    if mode == "0_based_half_open":
        return start, end
    return start, end


def parse_domain_annotations(
    raw_annotations: Any,
    sequence_length: int,
    flags: Optional[Dict[str, Any]] = None,
) -> List[DomainAnnotation]:
    """Parse and normalize antiSMASH annotations.

    Inputs:
        raw_annotations: list of dictionaries, JSON string, or Python literal
            string representation.
        sequence_length: Length used for clipping to valid residues.
        flags: Optional per-structure flag dictionary.
    Outputs:
        Sorted DomainAnnotation objects using 0-based half-open coordinates.
    Coordinate convention:
        Inputs may be 1-based inclusive, 1-based half-open, 0-based inclusive,
        or 0-based half-open. Outputs are 0-based half-open.
    Failure behavior:
        Raises ValueError if the top-level value is malformed. Individual
        invalid intervals are skipped and flagged.
    """

    raw_items = _parse_raw_annotations(raw_annotations)
    raw_intervals: List[Tuple[str, int, int]] = []
    for index, item in enumerate(raw_items):
        if not isinstance(item, Mapping):
            if flags is not None:
                mark_flag(flags, "malformed_annotation_items", f"item_{index + 1}")
            continue
        raw_intervals.append(_raw_interval_from_item(item, index))

    mode = _infer_annotation_coordinate_mode(raw_intervals)
    if flags is not None:
        mark_flag(flags, "annotation_coordinate_mode", mode)
        if mode != "0_based_half_open":
            mark_flag(flags, "coordinate_shift_detected", f"annotations:{mode}")

    domains: List[DomainAnnotation] = []
    for domain_type, raw_start, raw_end in raw_intervals:
        start, end = _convert_interval(raw_start, raw_end, mode)
        clipped_start = max(0, min(sequence_length, start))
        clipped_end = max(0, min(sequence_length, end))
        if (clipped_start, clipped_end) != (start, end) and flags is not None:
            mark_flag(flags, "annotation_clipped_to_sequence", True)
        if clipped_end <= clipped_start:
            if flags is not None:
                mark_flag(flags, "invalid_annotation_interval_skipped", f"{domain_type}:{raw_start}-{raw_end}")
            continue
        domains.append(
            DomainAnnotation(
                domain_type=domain_type,
                start=clipped_start,
                end=clipped_end,
                raw_start=raw_start,
                raw_end=raw_end,
            )
        )

    domains.sort(key=lambda domain: (domain.start, domain.end, domain.domain_type))
    return domains


def to_1based_inclusive(region: Tuple[int, int]) -> Tuple[int, int]:
    """Convert a 0-based half-open interval to 1-based inclusive coordinates.

    Empty intervals are represented with end < start, preserving the insertion
    point for linkers of length zero.
    """

    start, end = region
    if end <= start:
        return start + 1, start
    return start + 1, end


def from_1based_inclusive(start: int, end: int) -> Tuple[int, int]:
    """Convert a 1-based inclusive interval to 0-based half-open coordinates."""

    return start - 1, end


def edge_end_to_1based(edge: int) -> int:
    """Convert a 0-based half-open domain end edge to a 1-based inclusive end."""

    return edge


def edge_start_to_1based(edge: int) -> int:
    """Convert a 0-based domain start edge to a 1-based inclusive start."""

    return edge + 1


def load_contacts(contact_csv_path: Path, sequence_length: int, flags: Optional[Dict[str, Any]] = None) -> ContactData:
    """Load a residue contact CSV into a symmetric sparse contact set.

    Inputs:
        contact_csv_path: CSV containing residue-residue contact columns.
        sequence_length: Residue count used for coordinate validation.
        flags: Optional per-structure flag dictionary.
    Outputs:
        ContactData with unique contacts as sorted 0-based index pairs.
    Coordinate convention:
        Input columns may be 0-based or 1-based. Output contacts are 0-based.
    Failure behavior:
        Missing files raise FileNotFoundError so callers can skip refinement
        and output original antiSMASH coordinates.
    """

    if not contact_csv_path.exists():
        raise FileNotFoundError(contact_csv_path)

    contacts: Set[Tuple[int, int]] = set()
    total_rows = 0
    skipped_rows = 0
    duplicate_contacts = 0
    raw_pairs: List[Tuple[int, int]] = []
    residue_columns = ("", "")

    with contact_csv_path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError(f"contact CSV has no header: {contact_csv_path}")
        field_lookup = {field.lower().strip(): field for field in reader.fieldnames}
        column_pairs = [
            ("res_i", "res_j"),
            ("residue_i", "residue_j"),
            ("i", "j"),
            ("residue1", "residue2"),
            ("residue_1", "residue_2"),
            ("residue_idx_1", "residue_idx_2"),
            ("residue_idx_i", "residue_idx_j"),
            ("seq_idx_i", "seq_idx_j"),
            ("seq_i", "seq_j"),
        ]
        for left_name, right_name in column_pairs:
            if left_name in field_lookup and right_name in field_lookup:
                residue_columns = (field_lookup[left_name], field_lookup[right_name])
                break
        if not residue_columns[0]:
            raise ValueError(f"could not identify residue contact columns in {contact_csv_path}")

        chain_i = field_lookup.get("chain_i") or field_lookup.get("chain1")
        chain_j = field_lookup.get("chain_j") or field_lookup.get("chain2")
        if chain_i and chain_j and flags is not None:
            mark_flag(flags, "chain_columns_present", f"{chain_i},{chain_j}")

        for row in reader:
            total_rows += 1
            try:
                left = int(float(str(row[residue_columns[0]]).strip()))
                right = int(float(str(row[residue_columns[1]]).strip()))
            except Exception:
                skipped_rows += 1
                continue
            raw_pairs.append((left, right))

    if not raw_pairs:
        return ContactData(set(), total_rows, 0, skipped_rows, 0, "unknown_empty", residue_columns[0], residue_columns[1])

    min_index = min(min(pair) for pair in raw_pairs)
    max_index = max(max(pair) for pair in raw_pairs)
    if min_index == 0:
        correction = "0_based_no_shift"
        shift = 0
    elif 1 <= min_index and max_index <= sequence_length:
        correction = "1_based_minus_1"
        shift = -1
        if flags is not None:
            mark_flag(flags, "coordinate_shift_detected", "contacts:1_based_minus_1")
    else:
        correction = "assumed_0_based_out_of_range_filtered"
        shift = 0
        if flags is not None:
            mark_flag(flags, "contact_coordinate_assumption", correction)

    for left_raw, right_raw in raw_pairs:
        left = left_raw + shift
        right = right_raw + shift
        if left == right:
            skipped_rows += 1
            continue
        if left < 0 or right < 0 or left >= sequence_length or right >= sequence_length:
            skipped_rows += 1
            continue
        contact = (left, right) if left < right else (right, left)
        if contact in contacts:
            duplicate_contacts += 1
        contacts.add(contact)

    return ContactData(
        contacts=contacts,
        total_rows=total_rows,
        retained_contacts=len(contacts),
        skipped_contacts=skipped_rows,
        duplicate_contacts=duplicate_contacts,
        coordinate_correction=correction,
        residue_i_column=residue_columns[0],
        residue_j_column=residue_columns[1],
    )


def build_contact_helpers(contact_matrix_or_edges: Any, sequence_length: int) -> ContactHelpers:
    """Build sparse and optional dense helpers for contact counting.

    Inputs:
        contact_matrix_or_edges: ContactData, ContactHelpers, or iterable of
            residue index pairs.
        sequence_length: Sequence length.
    Outputs:
        ContactHelpers.
    Coordinate convention:
        Contacts are 0-based residue indices.
    Failure behavior:
        Invalid contacts are ignored.
    """

    if isinstance(contact_matrix_or_edges, ContactHelpers):
        return contact_matrix_or_edges
    if isinstance(contact_matrix_or_edges, ContactData):
        contacts = set(contact_matrix_or_edges.contacts)
    else:
        contacts = {
            (min(int(left), int(right)), max(int(left), int(right)))
            for left, right in contact_matrix_or_edges
            if int(left) != int(right)
        }

    contacts = {
        (left, right)
        for left, right in contacts
        if 0 <= left < sequence_length and 0 <= right < sequence_length and left != right
    }
    degree = [0] * sequence_length
    for left, right in contacts:
        degree[left] += 1
        degree[right] += 1

    matrix = None
    prefix = None
    if np is not None and sequence_length > 0:
        matrix = np.zeros((sequence_length, sequence_length), dtype=np.uint8)
        for left, right in contacts:
            matrix[left, right] = 1
            matrix[right, left] = 1
        prefix = matrix.cumsum(axis=0, dtype=np.int64).cumsum(axis=1, dtype=np.int64)

    return ContactHelpers(contacts=contacts, sequence_length=sequence_length, degree=degree, matrix=matrix, prefix=prefix)


def _as_contact_helpers(contacts: Any, sequence_length: Optional[int] = None) -> Optional[ContactHelpers]:
    if isinstance(contacts, ContactHelpers):
        return contacts
    if isinstance(contacts, ContactData):
        return build_contact_helpers(contacts, sequence_length or 0)
    return None


def _region_len(region: Tuple[int, int]) -> int:
    return max(0, region[1] - region[0])


def _clip_region(region: Tuple[int, int], sequence_length: int) -> Tuple[int, int]:
    start = max(0, min(sequence_length, region[0]))
    end = max(0, min(sequence_length, region[1]))
    return start, max(start, end)


def _prefix_rectangle_sum(prefix: Any, row_start: int, row_end: int, col_start: int, col_end: int) -> int:
    if row_end <= row_start or col_end <= col_start:
        return 0
    row_end_i = row_end - 1
    col_end_i = col_end - 1
    total = int(prefix[row_end_i, col_end_i])
    if row_start > 0:
        total -= int(prefix[row_start - 1, col_end_i])
    if col_start > 0:
        total -= int(prefix[row_end_i, col_start - 1])
    if row_start > 0 and col_start > 0:
        total += int(prefix[row_start - 1, col_start - 1])
    return total


def count_contacts_between(region_a: Tuple[int, int], region_b: Tuple[int, int], contacts: Any) -> int:
    """Count contacts between two residue regions.

    Inputs:
        region_a, region_b: 0-based half-open intervals.
        contacts: ContactHelpers, ContactData, or iterable/set of 0-based pairs.
    Outputs:
        Unique contact count. Within-region contacts are counted once.
    Coordinate convention:
        All intervals and contacts are 0-based.
    Failure behavior:
        Empty regions return zero.
    """

    helpers = contacts if isinstance(contacts, ContactHelpers) else None
    if helpers is not None and helpers.prefix is not None:
        a = _clip_region(region_a, helpers.sequence_length)
        b = _clip_region(region_b, helpers.sequence_length)
        if a[1] <= a[0] or b[1] <= b[0]:
            return 0
        rectangle = _prefix_rectangle_sum(helpers.prefix, a[0], a[1], b[0], b[1])
        if a == b:
            return rectangle // 2
        return rectangle

    if isinstance(contacts, ContactData):
        contact_set = contacts.contacts
    elif isinstance(contacts, ContactHelpers):
        contact_set = contacts.contacts
    else:
        contact_set = set(contacts)

    a_start, a_end = region_a
    b_start, b_end = region_b
    if a_end <= a_start or b_end <= b_start:
        return 0
    same_region = region_a == region_b
    count = 0
    for left, right in contact_set:
        left_in_a = a_start <= left < a_end
        right_in_a = a_start <= right < a_end
        if same_region:
            if left_in_a and right_in_a:
                count += 1
            continue
        left_in_b = b_start <= left < b_end
        right_in_b = b_start <= right < b_end
        if (left_in_a and right_in_b) or (right_in_a and left_in_b):
            count += 1
    return count


def _possible_contact_pairs(region_a: Tuple[int, int], region_b: Tuple[int, int]) -> int:
    len_a = _region_len(region_a)
    len_b = _region_len(region_b)
    if len_a == 0 or len_b == 0:
        return 0
    if region_a == region_b:
        return len_a * (len_a - 1) // 2
    return len_a * len_b


def normalized_contact_density(region_a: Tuple[int, int], region_b: Tuple[int, int], contacts: Any) -> float:
    """Return a normalized contact density for one or two regions.

    Inputs and outputs use 0-based half-open intervals. Empty denominators
    return zero instead of raising. Intra-region density uses the empirically
    scaled denominator contacts / possible^(1.66/2); between-region density
    uses the raw possible-pair count.
    """

    possible = _possible_contact_pairs(region_a, region_b)
    if possible <= 0:
        return 0.0
    denominator = possible ** (1.66 / 2)
    return count_contacts_between(region_a, region_b, contacts) / denominator


def _distance(left: Tuple[float, float, float], right: Tuple[float, float, float]) -> float:
    return math.sqrt((left[0] - right[0]) ** 2 + (left[1] - right[1]) ** 2 + (left[2] - right[2]) ** 2)


def _parse_ca_coordinates(pdb_path: Path) -> List[Tuple[float, float, float]]:
    coords: List[Tuple[float, float, float]] = []
    seen = set()
    with pdb_path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            atom_name = line[12:16].strip()
            if atom_name != "CA":
                continue
            chain_id = line[21].strip() or " "
            try:
                resseq = int(line[22:26])
                icode = line[26].strip()
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except Exception:
                continue
            key = (chain_id, resseq, icode)
            if key in seen:
                continue
            seen.add(key)
            coords.append((x, y, z))
    return coords


def _fallback_secondary_structure_from_ca(pdb_path: Path, sequence_length: int) -> List[str]:
    coords = _parse_ca_coordinates(pdb_path)
    ss = ["U"] * sequence_length
    if not coords:
        return ss

    limit = min(sequence_length, len(coords))
    for index in range(limit):
        ss[index] = "L"

    # This intentionally conservative fallback identifies clear helix-like and
    # extended stretches from local CA distances. It is not DSSP, but it gives
    # the scorer enough signal to avoid obvious structured cores when DSSP is
    # unavailable.
    for index in range(limit):
        helix_votes = 0
        extended_votes = 0
        for offset in (-1, 0, 1):
            i = index + offset
            if 0 <= i and i + 4 < limit:
                d14 = _distance(coords[i], coords[i + 4])
                if 5.0 <= d14 <= 7.3:
                    helix_votes += 1
                if d14 >= 10.0:
                    extended_votes += 1
            if 0 <= i and i + 2 < limit:
                d12 = _distance(coords[i], coords[i + 2])
                if d12 >= 6.0:
                    extended_votes += 1
        if helix_votes >= 2:
            ss[index] = "H"
        elif extended_votes >= 2:
            ss[index] = "E"
    return ss


def _map_dssp_code(code: str) -> str:
    if code in {"H", "G", "I"}:
        return "H"
    if code in {"E", "B"}:
        return "E"
    if code in {"T", "S", "-", " "}:
        return "L"
    return "U"


def _resolve_dssp_executable() -> Optional[str]:
    """Return the DSSP executable to use, honoring an explicit env override."""

    explicit = os.environ.get("SCORD_DSSP_EXECUTABLE", "").strip()
    if explicit:
        explicit_path = Path(explicit)
        if explicit_path.exists():
            return str(explicit_path)
        resolved = shutil.which(explicit)
        return resolved or explicit
    return shutil.which("mkdssp") or shutil.which("dssp")


def _pdb_starts_with_cryst1(pdb_path: Path) -> bool:
    with pdb_path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if line.strip():
                return line.startswith("CRYST1")
    return False


def _write_dssp_compatible_pdb(source_path: Path, output_path: Path) -> bool:
    """Write a DSSP-compatible PDB copy.

    Returns True when a dummy CRYST1 record was added. DSSP/mkdssp can reject
    AlphaFold/OpenFold-style PDBs that begin directly with ATOM records.
    """

    added_cryst1 = not _pdb_starts_with_cryst1(source_path)
    with source_path.open("r", encoding="utf-8", errors="ignore") as source, output_path.open(
        "w", encoding="utf-8", newline=""
    ) as output:
        if added_cryst1:
            output.write("CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1           1\n")
        shutil.copyfileobj(source, output)
    return added_cryst1


def compute_secondary_structure(pdb_path: Path, sequence_length: int, flags: Optional[Dict[str, Any]] = None) -> List[str]:
    """Compute per-residue secondary structure labels.

    Inputs:
        pdb_path: PDB file path.
        sequence_length: Number of residues expected.
        flags: Optional per-structure flag dictionary.
    Outputs:
        List of labels, one per residue: H, E, L, or U.
    Coordinate convention:
        List index is 0-based residue index.
    Failure behavior:
        Missing PDBs or DSSP failures return unknown/fallback labels and flag
        the structure; refinement can continue from contacts alone.
    """

    if not pdb_path.exists():
        if flags is not None:
            mark_flag(flags, "missing_pdb_file", True)
            mark_flag(flags, "secondary_structure_method", "unknown_missing_pdb")
        return ["U"] * sequence_length

    dssp_executable = _resolve_dssp_executable()
    if dssp_executable:
        try:
            from Bio.PDB import DSSP, PDBParser  # type: ignore

            parser = PDBParser(QUIET=True)
            structure = parser.get_structure("structure", str(pdb_path))
            model = next(structure.get_models())
            residue_to_index: Dict[Tuple[str, Any], int] = {}
            next_index = 0
            for chain in model:
                for residue in chain:
                    if residue.id[0] != " ":
                        continue
                    residue_to_index[(chain.id, residue.id)] = next_index
                    next_index += 1

            ss = ["U"] * sequence_length
            with tempfile.TemporaryDirectory(prefix="scord_dssp_") as tmp_dir:
                dssp_pdb_path = Path(tmp_dir) / pdb_path.name
                added_cryst1 = _write_dssp_compatible_pdb(pdb_path, dssp_pdb_path)
                dssp = DSSP(model, str(dssp_pdb_path), dssp=dssp_executable)
                for key in dssp.keys():
                    index = residue_to_index.get(key)
                    if index is None or index >= sequence_length:
                        continue
                    ss[index] = _map_dssp_code(str(dssp[key][2]))
            if flags is not None:
                mark_flag(flags, "secondary_structure_method", "dssp")
                mark_flag(flags, "dssp_executable", dssp_executable)
                if added_cryst1:
                    mark_flag(flags, "dssp_dummy_cryst1_added", True)
            return ss
        except Exception as exc:
            if flags is not None:
                mark_flag(flags, "dssp_unavailable", str(exc))

    else:
        if flags is not None:
            mark_flag(flags, "dssp_unavailable", True)

    ss = _fallback_secondary_structure_from_ca(pdb_path, sequence_length)
    if flags is not None:
        mark_flag(flags, "fallback_secondary_structure_used", True)
        mark_flag(flags, "secondary_structure_method", "fallback_ca_geometry")
        if all(label == "U" for label in ss):
            mark_flag(flags, "fallback_secondary_structure_no_ca_coordinates", True)
    return ss


def local_contact_density_vector(contacts: Any, sequence_length: int, radius: int = 5) -> List[float]:
    """Compute a smoothed local contact degree for every residue.

    Inputs:
        contacts: ContactHelpers, ContactData, or iterable of contact pairs.
        sequence_length: Sequence length.
        radius: Residues on each side used for smoothing.
    Outputs:
        List of local mean contact degrees.
    Coordinate convention:
        Index i describes residue i in 0-based coordinates.
    Failure behavior:
        Empty contact sets return zeros.
    """

    helpers = build_contact_helpers(contacts, sequence_length)
    densities: List[float] = []
    for index in range(sequence_length):
        start = max(0, index - radius)
        end = min(sequence_length, index + radius + 1)
        window = helpers.degree[start:end]
        densities.append(sum(window) / max(1, len(window)))
    return densities


def valley_score(edge: int, density: Sequence[float], radius: int = 5, flank: int = 10) -> float:
    """Score whether an edge lies in a local contact-density valley.

    Inputs:
        edge: 0-based half-open boundary edge between edge - 1 and edge.
        density: Per-residue local contact density.
        radius: Center window around the candidate edge.
        flank: Flanking window used as surrounding context.
    Outputs:
        Value in [0, 1], larger when the center is lower density than flanks.
    Coordinate convention:
        edge is a boundary coordinate, not a residue index.
    Failure behavior:
        Boundary edges outside the sequence return zero.
    """

    n = len(density)
    if n == 0 or edge < 0 or edge > n:
        return 0.0
    center_start = max(0, edge - radius)
    center_end = min(n, edge + radius)
    left_start = max(0, edge - flank - radius)
    left_end = max(0, edge - radius)
    right_start = min(n, edge + radius)
    right_end = min(n, edge + flank + radius)
    center = density[center_start:center_end]
    flanks = list(density[left_start:left_end]) + list(density[right_start:right_end])
    if not center or not flanks:
        return 0.0
    center_mean = sum(center) / len(center)
    flank_mean = sum(flanks) / len(flanks)
    if flank_mean <= EPSILON:
        return 0.0
    return max(0.0, min(1.0, (flank_mean - center_mean) / (flank_mean + EPSILON)))


def secondary_structure_penalty(ss: Sequence[str], edge: int, radius: int = 2) -> float:
    """Penalize boundaries that cut through or next to secondary structure.

    Inputs:
        ss: Per-residue labels H/E/L/U.
        edge: 0-based half-open boundary edge.
        radius: Residues on each side to inspect.
    Outputs:
        Mean penalty; H/E are high, loop is low, unknown is mild.
    Coordinate convention:
        edge is the boundary between residues edge - 1 and edge.
    Failure behavior:
        Empty windows return a mild unknown penalty.
    """

    if not ss:
        return SS_WEIGHTS["U"]
    start = max(0, edge - radius)
    end = min(len(ss), edge + radius)
    labels = ss[start:end]
    if not labels:
        return SS_WEIGHTS["U"]
    return sum(SS_WEIGHTS.get(label, SS_WEIGHTS["U"]) for label in labels) / len(labels)


def linker_contact_density(
    linker_region: Tuple[int, int],
    contacts: Any,
    left_region: Optional[Tuple[int, int]] = None,
    right_region: Optional[Tuple[int, int]] = None,
) -> float:
    """Compute normalized contact density involving the candidate linker.

    Inputs:
        linker_region: 0-based half-open linker interval.
        contacts: Contact data/helpers.
        left_region, right_region: Optional flanking domains.
    Outputs:
        Contacts within the linker plus contacts from linker to flanking
        domains divided by the corresponding possible pair count.
    Coordinate convention:
        All regions are 0-based half-open.
    Failure behavior:
        Empty linkers return zero density.
    """

    linker_len = _region_len(linker_region)
    if linker_len == 0:
        return 0.0
    total_contacts = count_contacts_between(linker_region, linker_region, contacts)
    total_possible = _possible_contact_pairs(linker_region, linker_region)
    if left_region is not None:
        total_contacts += count_contacts_between(left_region, linker_region, contacts)
        total_possible += _possible_contact_pairs(left_region, linker_region)
    if right_region is not None:
        total_contacts += count_contacts_between(linker_region, right_region, contacts)
        total_possible += _possible_contact_pairs(linker_region, right_region)
    if total_possible <= 0:
        return 0.0
    return total_contacts / total_possible


def linker_quality_score(
    linker_region: Tuple[int, int],
    contacts: Any,
    ss: Sequence[str],
    left_region: Optional[Tuple[int, int]] = None,
    right_region: Optional[Tuple[int, int]] = None,
) -> float:
    """Reward low-contact, loop-like linker regions.

    Inputs:
        linker_region: 0-based half-open linker interval.
        contacts: Contact data/helpers.
        ss: Per-residue secondary structure labels.
        left_region, right_region: Optional flanking domains.
    Outputs:
        Score in roughly [0, 1], where higher means more linker-like.
    Coordinate convention:
        All regions are 0-based half-open.
    Failure behavior:
        Empty linkers receive a neutral loop component and zero contact density.
    """

    density = linker_contact_density(linker_region, contacts, left_region, right_region)
    low_contact_score = 1.0 / (1.0 + 10.0 * density)
    start, end = linker_region
    labels = list(ss[max(0, start) : min(len(ss), end)])
    if not labels:
        loop_score = 0.5
    else:
        loop_score = sum(1.0 if label == "L" else 0.6 if label == "U" else 0.0 for label in labels) / len(labels)
    return 0.7 * low_contact_score + 0.3 * loop_score


def _intra_contact_score(left_region: Tuple[int, int], right_region: Tuple[int, int], contacts: Any) -> float:
    left_density = normalized_contact_density(left_region, left_region, contacts)
    right_density = normalized_contact_density(right_region, right_region, contacts)
    return (left_density + right_density) / 2.0


def _inter_contact_count_and_density(
    left_region: Tuple[int, int],
    linker_region: Tuple[int, int],
    right_region: Tuple[int, int],
    contacts: Any,
) -> Tuple[int, float]:
    components = [
        (left_region, linker_region),
        (linker_region, right_region),
        (left_region, right_region),
    ]
    total_contacts = 0
    total_possible = 0
    for region_a, region_b in components:
        total_contacts += count_contacts_between(region_a, region_b, contacts)
        total_possible += _possible_contact_pairs(region_a, region_b)
    density = total_contacts / total_possible if total_possible > 0 else 0.0
    return total_contacts, density


def summarize_pair_metrics(
    left_region: Tuple[int, int],
    linker_region: Tuple[int, int],
    right_region: Tuple[int, int],
    contacts: Any,
    ss: Sequence[str],
    ss_radius: int = 2,
) -> Dict[str, float]:
    """Summarize before/after diagnostics for a boundary pair.

    Inputs:
        left_region, linker_region, right_region: 0-based half-open regions.
        contacts: Contact helpers or sparse contacts.
        ss: Secondary structure labels.
        ss_radius: Edge penalty radius.
    Outputs:
        Dictionary of contact and secondary-structure diagnostics.
    Coordinate convention:
        All regions are 0-based half-open.
    Failure behavior:
        Empty regions produce zero densities where denominators vanish.
    """

    inter_contacts, inter_density = _inter_contact_count_and_density(left_region, linker_region, right_region, contacts)
    intra = _intra_contact_score(left_region, right_region, contacts)
    linker_density = linker_contact_density(linker_region, contacts, left_region, right_region)
    left_edge = left_region[1]
    right_edge = right_region[0]
    ss_penalty = secondary_structure_penalty(ss, left_edge, ss_radius) + secondary_structure_penalty(ss, right_edge, ss_radius)
    return {
        "inter_contacts": float(inter_contacts),
        "inter_density": inter_density,
        "linker_contact_density": linker_density,
        "intra_contact_score": intra,
        "intra_inter_ratio": log_contact_modularity(intra, inter_density),
        "secondary_structure_penalty": ss_penalty,
    }


def _length_penalty(linker_length: int, config: RefinementConfig) -> float:
    if linker_length < config.min_linker_len:
        return float(config.min_linker_len - linker_length)
    if linker_length > config.max_linker_len:
        return float(linker_length - config.max_linker_len)
    return 0.0


def _candidate_invalid_reason(
    left_domain: DomainAnnotation,
    right_domain: DomainAnnotation,
    eL: int,
    sR: int,
    config: RefinementConfig,
) -> Optional[str]:
    if eL <= left_domain.start + config.min_domain_len:
        return "left_domain_below_min_length"
    if sR >= right_domain.end - config.min_domain_len:
        return "right_domain_below_min_length"
    if eL > sR and not config.allow_overlap:
        return "overlap_not_allowed"
    linker_length = sR - eL
    if linker_length < config.min_linker_len:
        return "linker_below_min_length"
    if linker_length > config.max_linker_len:
        return "linker_above_max_length"
    return None


def score_candidate_pair(
    protein_id: str,
    pdb_filename: str,
    left_domain_index: int,
    right_domain_index: int,
    left_domain: DomainAnnotation,
    right_domain: DomainAnnotation,
    eL: int,
    sR: int,
    original_eL: int,
    original_sR: int,
    contacts: Any,
    ss: Sequence[str],
    density_vector: Sequence[float],
    config: RefinementConfig,
) -> CandidateScore:
    """Score one linker-aware candidate boundary pair.

    Inputs:
        left_domain/right_domain: Original antiSMASH domains.
        eL/sR: Candidate left end and right start edges.
        original_eL/original_sR: antiSMASH prior edges.
        contacts, ss, density_vector: Structural evidence.
        config: Search/scoring options and weights.
    Outputs:
        CandidateScore with transparent feature values and total score.
    Coordinate convention:
        Domains and edges are 0-based half-open. Output fields eL/sR are edges.
    Failure behavior:
        The scorer assumes the candidate is valid; callers reject invalid pairs.
    """

    linker_length = max(0, sR - eL)
    left_region = (left_domain.start, eL)
    linker_region = (min(eL, sR), max(eL, sR))
    right_region = (sR, right_domain.end)

    distance_penalty = abs(eL - original_eL) + abs(sR - original_sR)
    ss_penalty = secondary_structure_penalty(ss, eL, config.ss_radius) + secondary_structure_penalty(
        ss, sR, config.ss_radius
    )
    intra = _intra_contact_score(left_region, right_region, contacts)
    _, inter_density = _inter_contact_count_and_density(left_region, linker_region, right_region, contacts)
    separation = log_contact_modularity(intra, inter_density)
    linker_quality = linker_quality_score(linker_region, contacts, ss, left_region, right_region)
    valley = (
        valley_score(eL, density_vector, config.density_radius, config.valley_flank)
        + valley_score(sR, density_vector, config.density_radius, config.valley_flank)
    ) / 2.0
    length_penalty = _length_penalty(sR - eL, config)

    # antiSMASH is treated as a prior through the distance penalty, while the
    # structural terms can override it when contact valleys and linker quality
    # provide stronger evidence for moving both linker edges together.
    total = (
        config.w_intra * intra
        + config.w_separation * separation
        + config.w_linker * linker_quality
        + config.w_valley * valley
        - config.w_inter * inter_density
        - config.w_ss * ss_penalty
        - config.w_distance * distance_penalty
        - config.w_length * length_penalty
    )
    return CandidateScore(
        protein_id=protein_id,
        pdb_filename=pdb_filename,
        left_domain_index=left_domain_index,
        right_domain_index=right_domain_index,
        eL=eL,
        sR=sR,
        linker_length=linker_length,
        distance_penalty=float(distance_penalty),
        secondary_structure_penalty=float(ss_penalty),
        intra_contact_score=float(intra),
        inter_contact_score=float(inter_density),
        contact_separation_score=float(separation),
        linker_quality_score=float(linker_quality),
        valley_score=float(valley),
        length_penalty=float(length_penalty),
        total_score=float(total),
    )


def _edge_labels(ss: Sequence[str], edge: int, radius: int = 2) -> str:
    start = max(0, edge - radius)
    end = min(len(ss), edge + radius)
    return "".join(ss[start:end]) if end > start else "U"


def _compute_confidence(best: CandidateScore, second: Optional[CandidateScore], original: CandidateScore) -> float:
    margin = 1.0 if second is None else max(0.0, best.total_score - second.total_score)
    margin_component = min(1.0, margin / (abs(best.total_score) + abs(second.total_score if second else 0.0) + 1.0))
    improvement = max(0.0, best.total_score - original.total_score)
    improvement_component = min(1.0, improvement / (abs(original.total_score) + 1.0))
    if best.secondary_structure_penalty < original.secondary_structure_penalty:
        ss_component = 1.0
    elif best.secondary_structure_penalty == original.secondary_structure_penalty:
        ss_component = 0.5
    else:
        ss_component = 0.0
    return max(0.0, min(1.0, 0.45 * margin_component + 0.35 * improvement_component + 0.20 * ss_component))


def refine_pair(
    protein_id: str,
    pdb_filename: str,
    left_domain_index: int,
    right_domain_index: int,
    domains: Sequence[DomainAnnotation],
    contacts: Any,
    ss: Sequence[str],
    density_vector: Sequence[float],
    config: RefinementConfig,
) -> PairRefinementResult:
    """Refine the linker-aware boundary between two adjacent domains.

    Inputs:
        domains: Full ordered domain list.
        left_domain_index/right_domain_index: Adjacent domain indices.
        contacts, ss, density_vector: Structural evidence.
        config: Search/scoring options.
    Outputs:
        PairRefinementResult containing all scored candidates and diagnostics.
    Coordinate convention:
        All internal intervals and edges are 0-based half-open.
    Failure behavior:
        If no valid candidate exists, original antiSMASH edges are returned and
        the pair is flagged.
    """

    left_domain = domains[left_domain_index]
    right_domain = domains[right_domain_index]
    original_eL = left_domain.end
    original_sR = right_domain.start
    e_min = max(0, original_eL - config.search_window)
    e_max = min(len(ss), original_eL + config.search_window)
    s_min = max(0, original_sR - config.search_window)
    s_max = min(len(ss), original_sR + config.search_window)

    candidates: List[CandidateScore] = []
    for eL in range(e_min, e_max + 1):
        for sR in range(s_min, s_max + 1):
            invalid_reason = _candidate_invalid_reason(left_domain, right_domain, eL, sR, config)
            if invalid_reason:
                continue
            candidates.append(
                score_candidate_pair(
                    protein_id,
                    pdb_filename,
                    left_domain_index,
                    right_domain_index,
                    left_domain,
                    right_domain,
                    eL,
                    sR,
                    original_eL,
                    original_sR,
                    contacts,
                    ss,
                    density_vector,
                    config,
                )
            )

    flags: List[str] = []
    if not candidates:
        flags.append("no_valid_candidates_reverted_to_antismash")
        relaxed_config = RefinementConfig(**{**config.__dict__, "allow_overlap": True, "max_linker_len": max(config.max_linker_len, len(ss))})
        selected = score_candidate_pair(
            protein_id,
            pdb_filename,
            left_domain_index,
            right_domain_index,
            left_domain,
            right_domain,
            original_eL,
            original_sR,
            original_eL,
            original_sR,
            contacts,
            ss,
            density_vector,
            relaxed_config,
        )
        candidates = [selected]
        confidence = 0.0
    else:
        candidates.sort(key=lambda candidate: candidate.total_score, reverse=True)
        selected = candidates[0]
        original_candidates = [candidate for candidate in candidates if candidate.eL == original_eL and candidate.sR == original_sR]
        original_candidate = original_candidates[0] if original_candidates else score_candidate_pair(
            protein_id,
            pdb_filename,
            left_domain_index,
            right_domain_index,
            left_domain,
            right_domain,
            original_eL,
            original_sR,
            original_eL,
            original_sR,
            contacts,
            ss,
            density_vector,
            config,
        )
        second = candidates[1] if len(candidates) > 1 else None
        confidence = _compute_confidence(selected, second, original_candidate)

    original_linker = (original_eL, original_sR)
    refined_linker = (min(selected.eL, selected.sR), max(selected.eL, selected.sR))
    original_metrics = summarize_pair_metrics(
        (left_domain.start, original_eL),
        original_linker,
        (original_sR, right_domain.end),
        contacts,
        ss,
        config.ss_radius,
    )
    refined_metrics = summarize_pair_metrics(
        (left_domain.start, selected.eL),
        refined_linker,
        (selected.sR, right_domain.end),
        contacts,
        ss,
        config.ss_radius,
    )
    original_metrics["edge_labels_left"] = _edge_labels(ss, original_eL, config.ss_radius)  # type: ignore[assignment]
    original_metrics["edge_labels_right"] = _edge_labels(ss, original_sR, config.ss_radius)  # type: ignore[assignment]
    refined_metrics["edge_labels_left"] = _edge_labels(ss, selected.eL, config.ss_radius)  # type: ignore[assignment]
    refined_metrics["edge_labels_right"] = _edge_labels(ss, selected.sR, config.ss_radius)  # type: ignore[assignment]

    return PairRefinementResult(
        left_domain_index=left_domain_index,
        right_domain_index=right_domain_index,
        selected=selected,
        candidates=candidates,
        confidence=confidence,
        original_metrics=original_metrics,
        refined_metrics=refined_metrics,
        flags=flags,
    )


def resolve_global_domain_consistency(
    domains: Sequence[DomainAnnotation],
    pair_results: Sequence[PairRefinementResult],
    flags: Optional[Dict[str, Any]] = None,
) -> Tuple[List[Tuple[int, int]], List[List[str]], List[float]]:
    """Resolve refined starts/ends into globally consistent domain intervals.

    Inputs:
        domains: Original ordered domains.
        pair_results: Adjacent pair refinements.
        flags: Optional structure flag dictionary.
    Outputs:
        refined intervals, per-domain flags, and per-domain confidence.
    Coordinate convention:
        All intervals are 0-based half-open.
    Failure behavior:
        Invalid refined intervals are reverted to antiSMASH coordinates and
        flagged. Domain order is never changed.
    """

    refined = [(domain.start, domain.end) for domain in domains]
    domain_flags: List[List[str]] = [[] for _ in domains]
    confidence_parts: List[List[float]] = [[] for _ in domains]

    for result in pair_results:
        left_idx = result.left_domain_index
        right_idx = result.right_domain_index
        left_start, _ = refined[left_idx]
        _, right_end = refined[right_idx]
        refined[left_idx] = (left_start, result.selected.eL)
        refined[right_idx] = (result.selected.sR, right_end)
        confidence_parts[left_idx].append(result.confidence)
        confidence_parts[right_idx].append(result.confidence)

    for index, (start, end) in enumerate(refined):
        if start >= end:
            refined[index] = (domains[index].start, domains[index].end)
            domain_flags[index].append("invalid_refined_domain_reverted")
            if flags is not None:
                mark_flag(flags, "invalid_refined_domain_reverted", f"domain_{index}")

    confidences = [sum(parts) / len(parts) if parts else 0.0 for parts in confidence_parts]
    return refined, domain_flags, confidences


def candidate_score_to_row(candidate: CandidateScore, selected: CandidateScore) -> Dict[str, Any]:
    """Convert a candidate score to a TSV-ready row."""

    return {
        "protein_id": candidate.protein_id,
        "pdb_filename": candidate.pdb_filename,
        "left_domain_index": candidate.left_domain_index,
        "right_domain_index": candidate.right_domain_index,
        "candidate_left_end_1based": edge_end_to_1based(candidate.eL),
        "candidate_right_start_1based": edge_start_to_1based(candidate.sR),
        "candidate_linker_start_1based": candidate.eL + 1,
        "candidate_linker_end_1based": candidate.sR,
        "candidate_linker_length": candidate.linker_length,
        "distance_penalty": candidate.distance_penalty,
        "secondary_structure_penalty": candidate.secondary_structure_penalty,
        "intra_contact_score": candidate.intra_contact_score,
        "inter_contact_score": candidate.inter_contact_score,
        "contact_separation_score": candidate.contact_separation_score,
        "linker_quality_score": candidate.linker_quality_score,
        "valley_score": candidate.valley_score,
        "total_score": candidate.total_score,
        "is_selected": candidate.eL == selected.eL and candidate.sR == selected.sR,
        "flags": ";".join(candidate.flags),
    }


def _write_tsv(path: Path, rows: Sequence[Mapping[str, Any]], fieldnames: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_intermediates(
    intermediate_dir: Path,
    protein_id: str,
    pdb_filename: str,
    sequence: str,
    domains: Sequence[DomainAnnotation],
    ss: Sequence[str],
    density_vector: Sequence[float],
    contact_data: Optional[ContactData],
    pair_results: Sequence[PairRefinementResult],
    flags: Mapping[str, Any],
    config: RefinementConfig,
) -> None:
    """Write required per-structure intermediate outputs.

    Inputs:
        intermediate_dir: Root intermediates directory.
        protein_id/pdb_filename: Structure identifiers.
        sequence, domains, ss, density_vector, contact_data, pair_results,
        flags: Computed intermediate objects.
    Outputs:
        TSV and JSON files under intermediates/<pdb stem>/.
    Coordinate convention:
        Files include 1-based residue coordinates where user-facing and keep
        raw 0-based fields where useful for debugging.
    Failure behavior:
        Missing contacts produce an empty candidate table and contact summary.
    """

    structure_dir = intermediate_dir / safe_name(pdb_stem(pdb_filename))
    structure_dir.mkdir(parents=True, exist_ok=True)

    domain_rows = []
    for index, domain in enumerate(domains):
        start_1, end_1 = to_1based_inclusive((domain.start, domain.end))
        domain_rows.append(
            {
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
            }
        )
    _write_tsv(
        structure_dir / "normalized_domains.tsv",
        domain_rows,
        [
            "protein_id",
            "pdb_filename",
            "domain_index",
            "domain_type",
            "start_0based",
            "end_0based_exclusive",
            "start_1based",
            "end_1based",
            "raw_start",
            "raw_end",
        ],
    )

    ss_rows = []
    for index in range(max(len(sequence), len(ss))):
        ss_rows.append(
            {
                "residue_index_1based": index + 1,
                "residue": sequence[index] if index < len(sequence) else "",
                "secondary_structure": ss[index] if index < len(ss) else "U",
            }
        )
    _write_tsv(structure_dir / "secondary_structure.tsv", ss_rows, ["residue_index_1based", "residue", "secondary_structure"])

    density_rows = []
    for index in range(len(sequence)):
        density_rows.append(
            {
                "residue_index_1based": index + 1,
                "residue": sequence[index],
                "local_contact_density": density_vector[index] if index < len(density_vector) else 0.0,
                "contact_density_valley_score": valley_score(index, density_vector, config.density_radius, config.valley_flank),
            }
        )
    _write_tsv(
        structure_dir / "local_contact_density.tsv",
        density_rows,
        ["residue_index_1based", "residue", "local_contact_density", "contact_density_valley_score"],
    )

    candidate_rows: List[Dict[str, Any]] = []
    for result in pair_results:
        for candidate in result.candidates:
            candidate_rows.append(candidate_score_to_row(candidate, result.selected))
    candidate_fields = [
        "protein_id",
        "pdb_filename",
        "left_domain_index",
        "right_domain_index",
        "candidate_left_end_1based",
        "candidate_right_start_1based",
        "candidate_linker_start_1based",
        "candidate_linker_end_1based",
        "candidate_linker_length",
        "distance_penalty",
        "secondary_structure_penalty",
        "intra_contact_score",
        "inter_contact_score",
        "contact_separation_score",
        "linker_quality_score",
        "valley_score",
        "total_score",
        "is_selected",
        "flags",
    ]
    _write_tsv(structure_dir / "candidate_edge_scores.tsv", candidate_rows, candidate_fields)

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
    _write_tsv(
        structure_dir / "contact_summary.tsv",
        [contact_row],
        [
            "protein_id",
            "pdb_filename",
            "sequence_length",
            "total_contact_rows",
            "retained_contacts",
            "skipped_contacts",
            "duplicate_contacts",
            "coordinate_correction",
            "residue_i_column",
            "residue_j_column",
        ],
    )

    with (structure_dir / "flags.json").open("w", encoding="utf-8") as handle:
        json.dump(dict(flags), handle, indent=2, sort_keys=True)


def make_domain_output_rows(
    protein_id: str,
    pdb_filename: str,
    domains: Sequence[DomainAnnotation],
    refined_intervals: Sequence[Tuple[int, int]],
    domain_confidences: Sequence[float],
    global_flags: Mapping[str, Any],
    domain_flags: Sequence[Sequence[str]],
) -> List[Dict[str, Any]]:
    """Create final refined_domains.tsv rows."""

    global_flag_text = ";".join(sorted(key for key, value in global_flags.items() if value is True))
    rows = []
    for index, domain in enumerate(domains):
        refined_start, refined_end = refined_intervals[index]
        ant_start_1, ant_end_1 = to_1based_inclusive((domain.start, domain.end))
        ref_start_1, ref_end_1 = to_1based_inclusive((refined_start, refined_end))
        flags = [flag for flag in domain_flags[index]]
        if global_flag_text:
            flags.append(global_flag_text)
        rows.append(
            {
                "protein_id": protein_id,
                "pdb_filename": pdb_filename,
                "domain_index": index,
                "domain_type": domain.domain_type,
                "antismash_start_1based": ant_start_1,
                "antismash_end_1based": ant_end_1,
                "refined_start_1based": ref_start_1,
                "refined_end_1based": ref_end_1,
                "start_shift": refined_start - domain.start,
                "end_shift": refined_end - domain.end,
                "confidence": domain_confidences[index] if index < len(domain_confidences) else 0.0,
                "flags": ";".join(flags),
            }
        )
    return rows


def make_diagnostic_rows(
    protein_id: str,
    pdb_filename: str,
    domains: Sequence[DomainAnnotation],
    pair_results: Sequence[PairRefinementResult],
    global_flags: Mapping[str, Any],
) -> List[Dict[str, Any]]:
    """Create final boundary_refinement_diagnostics.tsv rows."""

    rows = []
    global_flag_text = ";".join(sorted(key for key, value in global_flags.items() if value is True))
    for result in pair_results:
        left = domains[result.left_domain_index]
        right = domains[result.right_domain_index]
        selected = result.selected
        original_linker_length = right.start - left.end
        refined_linker_length = selected.sR - selected.eL
        flags = list(result.flags)
        if global_flag_text:
            flags.append(global_flag_text)
        rows.append(
            {
                "protein_id": protein_id,
                "pdb_filename": pdb_filename,
                "left_domain_index": result.left_domain_index,
                "left_domain_type": left.domain_type,
                "right_domain_index": result.right_domain_index,
                "right_domain_type": right.domain_type,
                "original_left_end_1based": edge_end_to_1based(left.end),
                "original_right_start_1based": edge_start_to_1based(right.start),
                "refined_left_end_1based": edge_end_to_1based(selected.eL),
                "refined_right_start_1based": edge_start_to_1based(selected.sR),
                "left_end_shift": selected.eL - left.end,
                "right_start_shift": selected.sR - right.start,
                "original_linker_length": original_linker_length,
                "refined_linker_length": refined_linker_length,
                "original_inter_contacts": result.original_metrics["inter_contacts"],
                "refined_inter_contacts": result.refined_metrics["inter_contacts"],
                "original_linker_contact_density": result.original_metrics["linker_contact_density"],
                "refined_linker_contact_density": result.refined_metrics["linker_contact_density"],
                "original_intra_inter_ratio": result.original_metrics["intra_inter_ratio"],
                "refined_intra_inter_ratio": result.refined_metrics["intra_inter_ratio"],
                "original_secondary_structure_penalty": result.original_metrics["secondary_structure_penalty"],
                "refined_secondary_structure_penalty": result.refined_metrics["secondary_structure_penalty"],
                "original_secondary_structure_edges": f"{result.original_metrics['edge_labels_left']}|{result.original_metrics['edge_labels_right']}",
                "refined_secondary_structure_edges": f"{result.refined_metrics['edge_labels_left']}|{result.refined_metrics['edge_labels_right']}",
                "score": selected.total_score,
                "confidence": result.confidence,
                "flags": ";".join(flags),
            }
        )
    return rows


def _empty_contact_data(sequence_length: int) -> ContactData:
    return ContactData(set(), 0, 0, 0, 0, "missing_contact_file", "", "")


def refine_protein(
    row: Mapping[str, Any],
    pdb_dir: Path,
    contact_dir: Path,
    output_dir: Path,
    config: RefinementConfig,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Refine all adjacent antiSMASH boundaries for one dataframe row.

    Inputs:
        row: One dataframe row. It is processed independently even if another
            row has the same sequence or annotations.
        pdb_dir/contact_dir/output_dir: Input and output directories.
        config: Search/scoring options.
    Outputs:
        Final domain rows and diagnostic rows for aggregation.
    Coordinate convention:
        Internal refinement is 0-based half-open; returned rows are 1-based.
    Failure behavior:
        Missing contacts produce original antiSMASH coordinates and flags.
        Missing PDBs use unknown secondary structure but can still refine from
        contacts. Malformed annotations produce a diagnostic flag row.
    """

    raw_pdb = row.get("pdb_filename", "unknown.pdb")
    pdb_filename = normalize_pdb_filename(raw_pdb)
    protein_id = pdb_stem(pdb_filename)
    sequence = str(row.get("Sequence") or row.get("sequence") or row.get("fragment_sequence") or "")
    sequence = "".join(sequence.split())
    flags: Dict[str, Any] = {}

    log_message(config, f"Processing {protein_id}")
    pdb_path = resolve_existing_path(pdb_dir, pdb_filename)
    contact_filename = f"{pdb_stem(pdb_filename)}_contacts.csv"
    contact_path = resolve_existing_path(contact_dir, contact_filename)
    log_message(config, f"  PDB path: {pdb_path}")
    log_message(config, f"  Contact CSV path: {contact_path}")

    try:
        domains = parse_domain_annotations(row.get("fragment_domain_annotations_parsed"), len(sequence), flags)
    except Exception as exc:
        mark_flag(flags, "malformed_annotations", str(exc))
        write_intermediates(
            output_dir / "intermediates",
            protein_id,
            pdb_filename,
            sequence,
            [],
            ["U"] * len(sequence),
            [0.0] * len(sequence),
            None,
            [],
            flags,
            config,
        )
        diagnostic = {
            "protein_id": protein_id,
            "pdb_filename": pdb_filename,
            "left_domain_index": "",
            "left_domain_type": "",
            "right_domain_index": "",
            "right_domain_type": "",
            "original_left_end_1based": "",
            "original_right_start_1based": "",
            "refined_left_end_1based": "",
            "refined_right_start_1based": "",
            "original_linker_length": "",
            "refined_linker_length": "",
            "original_inter_contacts": "",
            "refined_inter_contacts": "",
            "original_linker_contact_density": "",
            "refined_linker_contact_density": "",
            "original_intra_inter_ratio": "",
            "refined_intra_inter_ratio": "",
            "original_secondary_structure_penalty": "",
            "refined_secondary_structure_penalty": "",
            "original_secondary_structure_edges": "",
            "refined_secondary_structure_edges": "",
            "score": "",
            "confidence": 0.0,
            "flags": "malformed_annotations",
        }
        return [], [diagnostic]

    log_message(config, f"  Domains parsed: {len(domains)}")

    ss = compute_secondary_structure(pdb_path, len(sequence), flags)
    log_message(config, f"  Secondary structure: {flags.get('secondary_structure_method', 'unknown')}")

    contact_data: Optional[ContactData]
    try:
        contact_data = load_contacts(contact_path, len(sequence), flags)
        log_message(config, f"  Contacts loaded: {contact_data.retained_contacts}")
    except FileNotFoundError:
        mark_flag(flags, "missing_contact_file", True)
        contact_data = None
        log_message(config, "  Contacts loaded: missing contact file")
    except Exception as exc:
        mark_flag(flags, "contact_file_parse_failed", str(exc))
        contact_data = None
        log_message(config, f"  Contacts loaded: parse failed ({exc})")

    if contact_data is None:
        helpers = build_contact_helpers(set(), len(sequence))
    else:
        helpers = build_contact_helpers(contact_data, len(sequence))
    density_vector = local_contact_density_vector(helpers, len(sequence), config.density_radius)

    pair_results: List[PairRefinementResult] = []
    if len(domains) < 2:
        mark_flag(flags, "insufficient_domains", True)
    elif contact_data is None:
        # Without contacts, preserve antiSMASH exactly and emit diagnostics with
        # unknown/secondary-structure-only context.
        for index in range(len(domains) - 1):
            left = domains[index]
            right = domains[index + 1]
            selected = score_candidate_pair(
                protein_id,
                pdb_filename,
                index,
                index + 1,
                left,
                right,
                left.end,
                right.start,
                left.end,
                right.start,
                helpers,
                ss,
                density_vector,
                config,
            )
            original_linker = (left.end, right.start)
            metrics = summarize_pair_metrics((left.start, left.end), original_linker, (right.start, right.end), helpers, ss, config.ss_radius)
            metrics["edge_labels_left"] = _edge_labels(ss, left.end, config.ss_radius)  # type: ignore[assignment]
            metrics["edge_labels_right"] = _edge_labels(ss, right.start, config.ss_radius)  # type: ignore[assignment]
            pair_results.append(
                PairRefinementResult(
                    left_domain_index=index,
                    right_domain_index=index + 1,
                    selected=selected,
                    candidates=[selected],
                    confidence=0.0,
                    original_metrics=metrics,
                    refined_metrics=dict(metrics),
                    flags=["missing_contact_file"],
                )
            )
    else:
        total_candidates = 0
        for index in range(len(domains) - 1):
            result = refine_pair(
                protein_id,
                pdb_filename,
                index,
                index + 1,
                domains,
                helpers,
                ss,
                density_vector,
                config,
            )
            pair_results.append(result)
            total_candidates += len(result.candidates)
        log_message(config, f"  Candidate edge pairs scored: {total_candidates}")
        selected_text = ", ".join(
            f"{result.left_domain_index}/{result.right_domain_index}:L{edge_end_to_1based(result.selected.eL)} R{edge_start_to_1based(result.selected.sR)}"
            for result in pair_results
        )
        log_message(config, f"  Selected refined edges: {selected_text}")

    refined_intervals, domain_flags, domain_confidences = resolve_global_domain_consistency(domains, pair_results, flags)

    domain_rows = make_domain_output_rows(
        protein_id,
        pdb_filename,
        domains,
        refined_intervals,
        domain_confidences,
        flags,
        domain_flags,
    )
    diagnostic_rows = make_diagnostic_rows(protein_id, pdb_filename, domains, pair_results, flags)

    write_intermediates(
        output_dir / "intermediates",
        protein_id,
        pdb_filename,
        sequence,
        domains,
        ss,
        density_vector,
        contact_data,
        pair_results,
        flags,
        config,
    )

    if config.make_plots and contact_data is not None:
        plot_contact_map(
            helpers,
            domains,
            refined_intervals,
            output_dir / "plots" / f"{safe_name(protein_id)}.png",
            title=protein_id,
        )

    return domain_rows, diagnostic_rows


def run_refinement_dataframe(
    dataframe: Any,
    pdb_dir: Path,
    contact_dir: Path,
    output_dir: Path,
    config: RefinementConfig,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Run refinement for every dataframe row independently.

    Inputs:
        dataframe: pandas.DataFrame-like object with iterrows.
        pdb_dir/contact_dir/output_dir: Input and output directories.
        config: Search/scoring options.
    Outputs:
        Aggregated final domain and diagnostic rows.
    Coordinate convention:
        Output rows are 1-based inclusive.
    Failure behavior:
        Per-row failures are converted to flags where possible; successful rows
        continue processing.
    """

    output_dir.mkdir(parents=True, exist_ok=True)
    all_domain_rows: List[Dict[str, Any]] = []
    all_diagnostic_rows: List[Dict[str, Any]] = []
    for _, row in dataframe.iterrows():
        row_mapping = row.to_dict() if hasattr(row, "to_dict") else dict(row)
        domain_rows, diagnostic_rows = refine_protein(row_mapping, pdb_dir, contact_dir, output_dir, config)
        all_domain_rows.extend(domain_rows)
        all_diagnostic_rows.extend(diagnostic_rows)
    write_final_outputs(output_dir, all_domain_rows, all_diagnostic_rows)
    return all_domain_rows, all_diagnostic_rows


DOMAIN_OUTPUT_FIELDS = [
    "protein_id",
    "pdb_filename",
    "domain_index",
    "domain_type",
    "antismash_start_1based",
    "antismash_end_1based",
    "refined_start_1based",
    "refined_end_1based",
    "start_shift",
    "end_shift",
    "confidence",
    "flags",
]


DIAGNOSTIC_OUTPUT_FIELDS = [
    "protein_id",
    "pdb_filename",
    "left_domain_index",
    "left_domain_type",
    "right_domain_index",
    "right_domain_type",
    "original_left_end_1based",
    "original_right_start_1based",
    "refined_left_end_1based",
    "refined_right_start_1based",
    "left_end_shift",
    "right_start_shift",
    "original_linker_length",
    "refined_linker_length",
    "original_inter_contacts",
    "refined_inter_contacts",
    "original_linker_contact_density",
    "refined_linker_contact_density",
    "original_intra_inter_ratio",
    "refined_intra_inter_ratio",
    "original_secondary_structure_penalty",
    "refined_secondary_structure_penalty",
    "original_secondary_structure_edges",
    "refined_secondary_structure_edges",
    "score",
    "confidence",
    "flags",
]


def write_final_outputs(
    output_dir: Path,
    domain_rows: Sequence[Mapping[str, Any]],
    diagnostic_rows: Sequence[Mapping[str, Any]],
) -> None:
    """Write final refined domain and boundary diagnostic TSVs."""

    _write_tsv(output_dir / "refined_domains.tsv", domain_rows, DOMAIN_OUTPUT_FIELDS)
    _write_tsv(output_dir / "boundary_refinement_diagnostics.tsv", diagnostic_rows, DIAGNOSTIC_OUTPUT_FIELDS)


def plot_contact_map(
    contacts: Any,
    domains: Sequence[DomainAnnotation],
    refined_intervals: Sequence[Tuple[int, int]],
    output_path: Path,
    title: str = "",
) -> None:
    """Plot contact map with original and refined domain edges.

    Inputs:
        contacts: ContactHelpers, ContactData, or sparse contact pairs.
        domains/refined_intervals: Original and refined domain intervals.
        output_path: PNG path.
    Outputs:
        PNG file.
    Coordinate convention:
        Plot axes are 1-based residue coordinates.
    Failure behavior:
        Missing matplotlib raises RuntimeError to caller.
    """

    import matplotlib.pyplot as plt

    helpers = contacts if isinstance(contacts, ContactHelpers) else build_contact_helpers(contacts, max((d.end for d in domains), default=0))
    output_path.parent.mkdir(parents=True, exist_ok=True)
    xs = [left + 1 for left, _ in helpers.contacts]
    ys = [right + 1 for _, right in helpers.contacts]
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(xs, ys, s=1, alpha=0.35, color="#264653", linewidths=0)
    ax.scatter(ys, xs, s=1, alpha=0.35, color="#264653", linewidths=0)
    for domain in domains:
        ax.axvline(domain.start + 1, color="#e76f51", linewidth=0.8, alpha=0.7)
        ax.axvline(domain.end, color="#e76f51", linewidth=0.8, alpha=0.7)
        ax.axhline(domain.start + 1, color="#e76f51", linewidth=0.8, alpha=0.7)
        ax.axhline(domain.end, color="#e76f51", linewidth=0.8, alpha=0.7)
    for start, end in refined_intervals:
        ax.axvline(start + 1, color="#2a9d8f", linewidth=1.0, alpha=0.8, linestyle="--")
        ax.axvline(end, color="#2a9d8f", linewidth=1.0, alpha=0.8, linestyle="--")
        ax.axhline(start + 1, color="#2a9d8f", linewidth=1.0, alpha=0.8, linestyle="--")
        ax.axhline(end, color="#2a9d8f", linewidth=1.0, alpha=0.8, linestyle="--")
    ax.set_xlabel("Residue")
    ax.set_ylabel("Residue")
    if title:
        ax.set_title(title)
    ax.set_aspect("equal", adjustable="box")
    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def evaluate_refinements_per_domain(output_dir: Path, make_plots: bool = False) -> Dict[str, Any]:
    """Evaluate original vs refined per-domain refinement diagnostics.

    Inputs:
        output_dir: Directory containing boundary_refinement_diagnostics.tsv.
        make_plots: Whether to save paired before/after summary plots.

    Outputs:
        Summary metric dictionary and evaluation_summary.tsv.

    Coordinate convention:
        Consumes output TSV columns in 1-based inclusive coordinates.

    Failure behavior:
        Empty diagnostics produce summary values without raising.
    """

    import pandas as pd
    import numpy as np

    diagnostics_path = output_dir / "boundary_refinement_diagnostics.tsv"

    diagnostics = (
        pd.read_csv(diagnostics_path, sep="\t")
        if diagnostics_path.exists()
        else pd.DataFrame()
    )

    if diagnostics.empty:
        summary = {
            "domain_count": 0,
            "median_change_intra_domain_density": "",
            "median_change_domain_to_outside_density": "",
            "median_change_contact_modularity": "",
            "median_change_flanking_linker_quality": "",
            "median_change_outside_edge_valley_score": "",
            "fraction_secondary_structure_penalty_improved": "",
            "fraction_domains_moved": "",
            "median_distance_from_antismash": "",
            "median_confidence": "",
        }

    else:

        numeric_columns = [
            "original_intra_domain_density",
            "refined_intra_domain_density",
            "original_domain_to_outside_density",
            "refined_domain_to_outside_density",
            "original_contact_modularity",
            "refined_contact_modularity",
            "original_flanking_linker_quality",
            "refined_flanking_linker_quality",
            "original_outside_edge_valley_score",
            "refined_outside_edge_valley_score",
            "original_secondary_structure_edge_penalty",
            "refined_secondary_structure_edge_penalty",
            "distance_from_antismash",
            "confidence",
        ]

        for column in numeric_columns:
            diagnostics[column] = pd.to_numeric(
                diagnostics[column],
                errors="coerce"
            )

        # ----------------------------
        # Movement
        # ----------------------------
        moved = (
            (diagnostics["original_start_1based"] != diagnostics["refined_start_1based"])
            |
            (diagnostics["original_end_1based"] != diagnostics["refined_end_1based"])
        )

        # ----------------------------
        # Secondary structure improvement
        # ----------------------------
        ss_better = (
            diagnostics["refined_secondary_structure_edge_penalty"]
            <
            diagnostics["original_secondary_structure_edge_penalty"]
        )

        # ----------------------------
        # Summary metrics
        # ----------------------------
        summary = {
            "domain_count": int(len(diagnostics)),

            "median_change_intra_domain_density":
                float(
                    (
                        diagnostics["refined_intra_domain_density"]
                        -
                        diagnostics["original_intra_domain_density"]
                    ).median()
                ),

            "median_change_domain_to_outside_density":
                float(
                    (
                        diagnostics["refined_domain_to_outside_density"]
                        -
                        diagnostics["original_domain_to_outside_density"]
                    ).median()
                ),

            "median_change_contact_modularity":
                float(
                    (
                        diagnostics["refined_contact_modularity"]
                        -
                        diagnostics["original_contact_modularity"]
                    ).median()
                ),

            "median_change_flanking_linker_quality":
                float(
                    (
                        diagnostics["refined_flanking_linker_quality"]
                        -
                        diagnostics["original_flanking_linker_quality"]
                    ).median()
                ),

            "median_change_outside_edge_valley_score":
                float(
                    (
                        diagnostics["refined_outside_edge_valley_score"]
                        -
                        diagnostics["original_outside_edge_valley_score"]
                    ).median()
                ),

            "fraction_secondary_structure_penalty_improved":
                float(ss_better.mean()),

            "fraction_domains_moved":
                float(moved.mean()),

            "median_distance_from_antismash":
                float(diagnostics["distance_from_antismash"].median()),

            "median_confidence":
                float(diagnostics["confidence"].median()),
        }

        # ============================================================
        # PLOTS
        # ============================================================
        if make_plots:

            import matplotlib.pyplot as plt

            plots_dir = output_dir / "plots"
            plots_dir.mkdir(parents=True, exist_ok=True)

            paired_metrics = [
                (
                    "intra_domain_density",
                    "Intra-domain density"
                ),
                (
                    "domain_to_outside_density",
                    "Domain-to-outside density"
                ),
                (
                    "contact_modularity",
                    "Contact modularity"
                ),
                (
                    "flanking_linker_quality",
                    "Flanking linker quality"
                ),
                (
                    "outside_edge_valley_score",
                    "Outside edge valley score"
                ),
            ]

            for metric, label in paired_metrics:

                fig, ax = plt.subplots(figsize=(5, 5))

                x = diagnostics[f"original_{metric}"].values
                y = diagnostics[f"refined_{metric}"].values

                ax.plot(x, y, "o", alpha=0.5)

                min_val = np.nanmin([x.min(), y.min()])
                max_val = np.nanmax([x.max(), y.max()])

                ax.plot(
                    [min_val, max_val],
                    [min_val, max_val],
                    "--",
                    linewidth=1
                )

                ax.set_xlabel(f"Original {label}")
                ax.set_ylabel(f"Refined {label}")
                ax.set_title(label)

                fig.tight_layout()

                fig.savefig(
                    plots_dir / f"{metric}_paired.png",
                    dpi=300
                )

                plt.close(fig)

    _write_tsv(
        output_dir / "evaluation_summary.tsv",
        [summary],
        list(summary.keys())
    )

    return summary


def evaluate_refinements_pairwise(output_dir: Path, make_plots: bool = False) -> Dict[str, Any]:
    """Evaluate original vs refined pairwise boundary diagnostics."""

    import pandas as pd

    diagnostics_path = output_dir / "boundary_refinement_diagnostics.tsv"
    diagnostics = pd.read_csv(diagnostics_path, sep="\t") if diagnostics_path.exists() else pd.DataFrame()

    if diagnostics.empty:
        summary = {
            "boundary_pair_count": 0,
            "median_change_linker_length": "",
            "median_change_linker_contact_density": "",
            "median_change_intra_inter_ratio": "",
            "fraction_secondary_structure_penalty_improved": "",
            "fraction_boundaries_moved": "",
            "median_confidence": "",
        }
    else:
        numeric_columns = [
            "original_left_end_1based",
            "original_right_start_1based",
            "refined_left_end_1based",
            "refined_right_start_1based",
            "original_linker_length",
            "refined_linker_length",
            "original_linker_contact_density",
            "refined_linker_contact_density",
            "original_intra_inter_ratio",
            "refined_intra_inter_ratio",
            "original_secondary_structure_penalty",
            "refined_secondary_structure_penalty",
            "confidence",
        ]
        for column in numeric_columns:
            if column in diagnostics.columns:
                diagnostics[column] = pd.to_numeric(diagnostics[column], errors="coerce")

        moved = (
            (diagnostics["original_left_end_1based"] != diagnostics["refined_left_end_1based"])
            | (diagnostics["original_right_start_1based"] != diagnostics["refined_right_start_1based"])
        )
        ss_better = diagnostics["refined_secondary_structure_penalty"] < diagnostics["original_secondary_structure_penalty"]
        summary = {
            "boundary_pair_count": int(len(diagnostics)),
            "median_change_linker_length": float((diagnostics["refined_linker_length"] - diagnostics["original_linker_length"]).median()),
            "median_change_linker_contact_density": float(
                (diagnostics["refined_linker_contact_density"] - diagnostics["original_linker_contact_density"]).median()
            ),
            "median_change_intra_inter_ratio": float(
                (diagnostics["refined_intra_inter_ratio"] - diagnostics["original_intra_inter_ratio"]).median()
            ),
            "fraction_secondary_structure_penalty_improved": float(ss_better.mean()),
            "fraction_boundaries_moved": float(moved.mean()),
            "median_confidence": float(diagnostics["confidence"].median()),
        }

    _write_tsv(output_dir / "evaluation_summary.tsv", [summary], list(summary.keys()))
    return summary


def evaluate_refinements(output_dir: Path, make_plots: bool = False, model: Optional[str] = None) -> Dict[str, Any]:
    """Evaluate refinement outputs, auto-detecting pairwise vs per-domain diagnostics."""

    import pandas as pd

    diagnostics_path = output_dir / "boundary_refinement_diagnostics.tsv"
    if model == "per_domain":
        return evaluate_refinements_per_domain(output_dir, make_plots=make_plots)
    if model == "pairwise":
        return evaluate_refinements_pairwise(output_dir, make_plots=make_plots)
    if not diagnostics_path.exists():
        return evaluate_refinements_per_domain(output_dir, make_plots=make_plots)

    columns = set(pd.read_csv(diagnostics_path, sep="\t", nrows=0).columns)
    if {"original_intra_domain_density", "refined_intra_domain_density"}.issubset(columns):
        return evaluate_refinements_per_domain(output_dir, make_plots=make_plots)
    return evaluate_refinements_pairwise(output_dir, make_plots=make_plots)
