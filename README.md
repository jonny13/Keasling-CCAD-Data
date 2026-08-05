# Linker-Aware antiSMASH Boundary Refinement

This package refines PKS/NRPS protein-fragment domain boundaries using antiSMASH
annotations as a prior and structural evidence from contact lists, PDB files,
and sequence context.

The key design choice is paired-edge refinement: for each adjacent domain pair,
the left C-terminal edge and right N-terminal edge are searched together. This
lets the model choose a linker region rather than optimizing one boundary in
isolation.

## Files

- `refine_antismash_boundaries.py`: command-line entrypoint
- `boundary_refinement_utils.py`: reusable parsing, scoring, refinement, output, and evaluation functions
- `tests/test_boundary_refinement_utils.py`: minimal pytest coverage for core behavior
- `requirements.txt`: optional Python dependencies

## Input

The input dataframe must contain one row per structure/model. Rows are processed
independently, even when sequences or annotations are identical.

Required or recognized columns:

- `pdb_filename`
- `Sequence`, `sequence`, or `fragment_sequence`
- `fragment_domain_annotations_parsed`

PDB lookup:

```text
extracted_pdb_files/[pdb_filename]
```

If `pdb_filename` lacks `.pdb`, the suffix is appended.

Contact lookup:

```text
contact_lists_any_atom_5A/[pdb_filename_without_.pdb]_contacts.csv
```

Supported dataframe formats: CSV, TSV, pickle, and parquet.

## Usage

```bash
python refine_antismash_boundaries.py \
  --input_dataframe fragments_for_splitting_COREONLY.csv \
  --pdb_dir extracted_pdb_files \
  --contact_dir contact_lists_any_atom_5A \
  --output_dir refined_boundary_output \
  --search_window 30 \
  --min_domain_len 40 \
  --min_linker_len 0 \
  --max_linker_len 150 \
  --make_plots \
  --evaluate \
  --verbose
```

## Scoring

Internally all coordinates are 0-based half-open intervals `[start, end)`.
Outputs are 1-based inclusive intervals.

For each adjacent pair, candidates are scored as:

```text
score =
  + w_intra      * intra_contact_score
  + w_separation * contact_separation_score
  + w_linker     * linker_quality_score
  + w_valley     * valley_score
  - w_inter      * inter_contact_score
  - w_ss         * secondary_structure_penalty
  - w_distance   * distance_penalty
  - w_length     * linker_length_penalty
```

Default weights match the request:

```text
w_intra=1.0
w_separation=2.0
w_linker=1.5
w_valley=1.0
w_inter=2.0
w_ss=3.0
w_distance=0.1
w_length=0.5
```

antiSMASH is treated as a prior through `distance_penalty`, so boundaries stay
near the original annotation unless contacts, linker quality, and secondary
structure avoidance justify moving them.

## Outputs

Final outputs:

- `refined_domains.tsv`
- `boundary_refinement_diagnostics.tsv`
- `evaluation_summary.tsv` when `--evaluate` or `--evaluate_only` is used
- `plots/` when `--make_plots` is used

Required intermediates are written per structure under:

```text
output_dir/intermediates/[pdb_stem]/
```

Each structure directory contains:

- `normalized_domains.tsv`
- `secondary_structure.tsv`
- `local_contact_density.tsv`
- `candidate_edge_scores.tsv`
- `contact_summary.tsv`
- `flags.json`

## Secondary Structure

The pipeline tries Bio.PDB DSSP when `mkdssp` or `dssp` is available. If DSSP
is unavailable, it falls back to a conservative CA-geometry approximation and
records flags:

- `dssp_unavailable`
- `fallback_secondary_structure_used`
- `secondary_structure_method`

If the PDB is missing, contacts can still drive refinement, but secondary
structure is marked unknown.

## Missing Data Behavior

- Missing contact file: refinement is skipped for that structure, original
  antiSMASH coordinates are emitted, and `missing_contact_file` is flagged.
- Missing PDB file: contact-based refinement still runs with unknown secondary
  structure and `missing_pdb_file` is flagged.
- Fewer than two domains: original domains are emitted with `insufficient_domains`.
- Malformed annotations: the structure is skipped and a diagnostic flag row is emitted.

## Tests

```bash
pytest tests/test_boundary_refinement_utils.py
```

The tests cover filename normalization, annotation parsing, coordinate
conversion, contact counting, candidate scoring, and independent processing of
two rows that share a sequence but have different `pdb_filename` values.
