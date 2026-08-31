# SCoRD: Structure-Guided antiSMASH Boundary Refinement

SCoRD refines PKS/NRPS protein-fragment domain boundaries using antiSMASH
annotations as a prior plus structural evidence from residue contact lists, PDB
files, and sequence context.

The default workflow is the per-domain model. It optimizes each annotated domain
interval independently, then resolves invalid overlaps. The repository also
contains an older pairwise boundary model that searches adjacent domain edges
together.

## Files

- `prepare_scord_input_table.py`: builds the lean SCoRD input table from an upstream CCAD fragment table and removes linker domains by default
- `generate_sparse_contact_csvs.py`: creates `*_contacts.csv` and `*_residues.csv` files from PDB structures
- `refine_antismash_boundaries.py`: main SCoRD command-line entrypoint
- `per_domain_refinement.py`: default per-domain scoring and refinement model
- `boundary_refinement_utils.py`: shared parsing, contact handling, pairwise model, output, plotting, and evaluation functions
- `visualization_utils.py`: optional post-run histogram/visualization helpers
- `find_bad_antismash_boundaries.py`: optional downstream ranking of examples where SCoRD improves antiSMASH boundaries
- `plot_bad_boundary_examples.py`: optional downstream publication-style contact-map plotting
- `tests/test_boundary_refinement_utils.py`: pytest coverage for core behavior

## Inputs

The SCoRD input dataframe must contain one row per structure/model. Rows are
processed independently, even when sequences or annotations are identical.

Required or recognized columns:

- `pdb_filename`
- `Sequence`, `sequence`, or `fragment_sequence`
- `fragment_domain_annotations_parsed`

Recommended prepared input:

```text
data/boundary_processing_seqs.csv
```

PDB lookup:

```text
extracted_pdb_files/[pdb_filename]
```

Contact lookup:

```text
contact_lists_any_atom_5A/[pdb_filename_without_.pdb]_contacts.csv
```

Supported dataframe formats for the SCoRD runner: CSV, TSV, pickle, and parquet.

## Setup Workflow

If `data/boundary_processing_seqs.csv` and `contact_lists_any_atom_5A/` already
exist, you can skip directly to "Run SCoRD".

### 1. Prepare the SCoRD input table

PowerShell:

```powershell
python prepare_scord_input_table.py `
  --input_csv data/fragments_for_splitting_COREONLY.csv `
  --output_csv data/boundary_processing_seqs.csv `
  --sample_csv data/boundary_processing_seqs_sample.csv
```

Bash:

```bash
python prepare_scord_input_table.py \
  --input_csv data/fragments_for_splitting_COREONLY.csv \
  --output_csv data/boundary_processing_seqs.csv \
  --sample_csv data/boundary_processing_seqs_sample.csv
```

By default this removes domains whose type ends in `L`, matching the notebook
setup used for SCoRD boundary processing. Use `--drop_linker_suffix ""` to keep
all domains.

### 2. Generate sparse contact CSVs

PowerShell:

```powershell
python generate_sparse_contact_csvs.py `
  --input_dataframe data/boundary_processing_seqs.csv `
  --pdb_dir extracted_pdb_files `
  --contact_dir contact_lists_any_atom_5A `
  --distance_cutoff 5.0 `
  --seq_sep 5 `
  --skip_existing
```

Bash:

```bash
python generate_sparse_contact_csvs.py \
  --input_dataframe data/boundary_processing_seqs.csv \
  --pdb_dir extracted_pdb_files \
  --contact_dir contact_lists_any_atom_5A \
  --distance_cutoff 5.0 \
  --seq_sep 5 \
  --skip_existing
```

Contact definition:

- first PDB model only
- standard amino-acid residues only
- same chain only
- any atom within `5.0` Angstroms
- residues must be more than `5` positions apart in sequence
- output contact columns are `residue_idx_1,residue_idx_2`

## Run SCoRD

PowerShell:

```powershell
python refine_antismash_boundaries.py `
  --input_dataframe data/boundary_processing_seqs.csv `
  --pdb_dir extracted_pdb_files `
  --contact_dir contact_lists_any_atom_5A `
  --output_dir refined_boundary_output `
  --model per_domain `
  --search_window 30 `
  --min_domain_len 40 `
  --max_domain_len 500 `
  --make_plots `
  --evaluate `
  --verbose
```

Bash:

```bash
python refine_antismash_boundaries.py \
  --input_dataframe data/boundary_processing_seqs.csv \
  --pdb_dir extracted_pdb_files \
  --contact_dir contact_lists_any_atom_5A \
  --output_dir refined_boundary_output \
  --model per_domain \
  --search_window 30 \
  --min_domain_len 40 \
  --max_domain_len 500 \
  --make_plots \
  --evaluate \
  --verbose
```

To run the older paired-edge model, use `--model pairwise` and optionally tune
`--min_linker_len`, `--max_linker_len`, `--w_intra`, `--w_separation`,
`--w_linker`, `--w_valley`, and `--w_inter`.

## Scoring

Internally all coordinates are 0-based half-open intervals `[start, end)`.
Outputs are 1-based inclusive intervals.

For the default per-domain model, candidates are scored with:

```text
score =
  + w_intra_density    * intra_domain_density
  - w_outside_density  * domain_to_outside_density
  + w_modularity       * contact_modularity
  + w_flanking_linker  * flanking_linker_quality
  + w_outside_valley   * outside_edge_valley_score
  - w_ss               * secondary_structure_edge_penalty
  - w_distance         * distance_from_antismash
  - w_length           * domain_length_penalty
```

antiSMASH is treated as a prior through the distance penalty, so boundaries stay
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

Each per-domain structure directory contains:

- `normalized_domains.tsv`
- `secondary_structure.tsv`
- `local_contact_density.tsv`
- `domain_candidate_scores.tsv`
- `contact_summary.tsv`
- `flags.json`

The pairwise model writes `candidate_edge_scores.tsv` instead of
`domain_candidate_scores.tsv`.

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

- Missing contact file: original antiSMASH coordinates are emitted and `missing_contact_file` is flagged.
- Missing PDB file: contact-based refinement still runs with unknown secondary structure and `missing_pdb_file` is flagged.
- Fewer than two domains in pairwise mode: original domains are emitted with `insufficient_domains`.
- Malformed annotations: the structure is skipped or flagged where possible.

## Dependencies

The current repo does not include a dedicated SCoRD `requirements.txt`.
Expected packages are:

- `pandas`
- `numpy`
- `biopython`
- `matplotlib`
- `seaborn`
- `pytest` for tests

External `mkdssp` or `dssp` is optional.

## Tests

```bash
pytest tests/test_boundary_refinement_utils.py
```

The tests cover filename normalization, annotation parsing, coordinate
conversion, contact counting, candidate scoring, and independent processing of
two rows that share a sequence but have different `pdb_filename` values.
