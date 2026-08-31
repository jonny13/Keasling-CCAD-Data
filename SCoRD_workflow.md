# SCoRD Workflow And Repository File Audit

SCoRD is the script-based antiSMASH boundary refinement workflow centered on
`refine_antismash_boundaries.py`. It now has reproducible setup scripts for the
pieces that were previously embedded in `thesis_setup.ipynb`.

## Recommended Workflow

1. Prepare the lean input dataframe:

```powershell
python prepare_scord_input_table.py `
  --input_csv data/fragments_for_splitting_COREONLY.csv `
  --output_csv data/boundary_processing_seqs.csv `
  --sample_csv data/boundary_processing_seqs_sample.csv
```

2. Generate sparse any-atom 5 Angstrom contact CSVs:

```powershell
python generate_sparse_contact_csvs.py `
  --input_dataframe data/boundary_processing_seqs.csv `
  --pdb_dir extracted_pdb_files `
  --contact_dir contact_lists_any_atom_5A `
  --distance_cutoff 5.0 `
  --seq_sep 5 `
  --skip_existing
```

3. Run SCoRD:

```powershell
python refine_antismash_boundaries.py `
  --input_dataframe data/boundary_processing_seqs.csv `
  --pdb_dir extracted_pdb_files `
  --contact_dir contact_lists_any_atom_5A `
  --output_dir refined_boundary_output `
  --model per_domain `
  --evaluate `
  --verbose
```

Use Bash line continuations (`\`) instead of PowerShell backticks on Linux,
macOS, or Git Bash.

## What `thesis_setup.ipynb` Did

SCoRD-relevant notebook work:

- Loaded an upstream CCAD table such as `fragments_for_prediction_final_COREONLY_with_unidoc.csv`.
- Expanded a `pdb_filenames` list column into one row per `pdb_filename`.
- Normalized PDB filenames from forms like `model0` to `model_0`.
- Parsed PDBs from `extracted_pdb_files/`.
- Generated sparse contact files in `contact_lists_any_atom_5A/`.
- Generated matching residue-index files in `contact_lists_any_atom_5A/`.
- Added contact metadata columns such as `mean_contact_density_any_atom_5A`, `num_contacts_any_atom_5A`, `contact_list_file_any_atom_5A`, `contact_residue_index_file`, and `contact_density_per_residue_any_atom_5A`.
- Built the lean SCoRD input files `boundary_processing_seqs.csv` and `boundary_processing_seqs_sample.csv`.
- Removed linker domains whose domain type ends in `L`.

Thesis-only notebook work:

- Compared antiSMASH and UniDoc contact assignments.
- Computed antiSMASH and UniDoc interdomain/intradomain contact ratios.
- Computed boundary contact-density profiles.
- Produced plots and larger analysis tables such as `original_combined_expanded_CCAD_df.csv` and `new_combined_expanded_CCAD_df.csv`.

The first group is now covered by scripts. The thesis-only work is not needed to
run or reproduce SCoRD refinement.

## Minimum Files Needed To Run SCoRD

| Path | Required? | Why it matters |
| --- | --- | --- |
| `prepare_scord_input_table.py` | Setup | Creates `data/boundary_processing_seqs.csv` from upstream data and removes linker domains by default. |
| `generate_sparse_contact_csvs.py` | Setup | Creates `*_contacts.csv` and `*_residues.csv` from PDB files using the notebook's same sparse-contact definition. |
| `refine_antismash_boundaries.py` | Yes | Main CLI entrypoint. Selects model, loads input dataframe, runs refinement, optional visualizations, and evaluation. |
| `per_domain_refinement.py` | Yes for default SCoRD | Implements the default `--model per_domain` scoring workflow. |
| `boundary_refinement_utils.py` | Yes | Shared implementation for parsing, contacts, secondary structure, pairwise model, outputs, plots, and evaluation. |
| `data/boundary_processing_seqs.csv` | Yes after setup | Lean full input dataframe with `fragment_domain_annotations_parsed`, `fragment_sequence`, and `pdb_filename`. |
| `extracted_pdb_files/` | Yes for full structural run | Source PDB files used to generate contacts and derive secondary structure. |
| `contact_lists_any_atom_5A/*_contacts.csv` | Yes for SCoRD scoring | Main structural signal used by SCoRD. |
| `tests/test_boundary_refinement_utils.py` | Strongly keep | Regression coverage for the core workflow. |
| `README.md` | Strongly keep | User-facing instructions. |

Optional but useful:

| Path | Role |
| --- | --- |
| `visualization_utils.py` | Optional post-run histogram plotting. Sequence contact-map loading is incomplete. |
| `find_bad_antismash_boundaries.py` | Optional post-run ranking of domains where SCoRD improves antiSMASH boundaries. |
| `plot_bad_boundary_examples.py` | Optional post-run contact-map plotting for ranked examples. |
| `data/boundary_processing_seqs_sample.csv` | Optional smoke-test/demo input. |

## Contact CSV Generation Details

The generated contact files use this definition:

- first model only
- standard amino-acid residues only
- same chain only
- any atom within `5.0` Angstroms
- residues must be more than `5` sequence positions apart
- output sparse pairs are stored as `residue_idx_1,residue_idx_2`

The paired `*_residues.csv` files map `residue_idx` back to chain ID, sequence
index, PDB residue number, insertion code, and residue name. SCoRD currently
loads only `*_contacts.csv`; downstream analysis scripts may use
`*_residues.csv`.

## Function Map

### `prepare_scord_input_table.py`

- `explode_pdb_filenames()`: Converts upstream `pdb_filenames` lists to one `pdb_filename` per row.
- `normalize_pdb_filename()`: Normalizes PDB basename and `model` naming.
- `remove_linker_domains()`: Drops domains whose type ends in `L`.
- `build_scord_input_table()`: Produces the lean SCoRD dataframe.
- `main()`: CLI wrapper that writes full and sampled input CSVs.

### `generate_sparse_contact_csvs.py`

- `collect_residues()`: Reads the first PDB model and collects standard amino-acid residues and atoms.
- `build_sparse_contact_list()`: Uses Bio.PDB `NeighborSearch` to identify residue-residue contacts.
- `per_residue_contact_density()`: Computes simple per-residue contact counts and mean density metadata.
- `write_sparse_contacts()`: Writes one PDB's contacts/residue map and returns metadata.
- `main()`: CLI wrapper over all unique `pdb_filename` values.

### `refine_antismash_boundaries.py`

- `build_parser()`: Defines the SCoRD CLI arguments.
- `config_from_args(args)`: Builds `PerDomainConfig` or `RefinementConfig`.
- `main()`: Runs evaluation-only mode, full refinement, optional visualization, and evaluation.

### `per_domain_refinement.py`

- `PerDomainConfig`: Per-domain search/scoring parameters.
- `DomainCandidateScore`: Metrics and total score for one candidate domain interval.
- `DomainRefinementResult`: Selected candidate, candidates, confidence, metrics, and flags.
- `score_domain_candidate()`: Combines contact, linker, secondary-structure, distance, and length metrics.
- `refine_domain()`: Searches candidate starts/ends around one antiSMASH domain.
- `resolve_global_domain_consistency_per_domain()`: Resolves invalid overlaps.
- `refine_protein_per_domain()`: Runs one input row.
- `run_refinement_dataframe_per_domain()`: Runs the default model over the full dataframe and writes final outputs.

### `boundary_refinement_utils.py`

- Data/config classes: `DomainAnnotation`, `ContactData`, `ContactHelpers`, `RefinementConfig`, `CandidateScore`, `PairRefinementResult`.
- Input/path helpers: `load_input_dataframe()`, `normalize_pdb_filename()`, `pdb_stem()`, `resolve_existing_path()`, `safe_name()`.
- Annotation parsing: `parse_domain_annotations()`, coordinate conversion helpers.
- Contact loading/counting: `load_contacts()`, `build_contact_helpers()`, `count_contacts_between()`, `normalized_contact_density()`.
- Secondary structure: `compute_secondary_structure()` with DSSP and CA-geometry fallback.
- Pairwise model: `score_candidate_pair()`, `refine_pair()`, `resolve_global_domain_consistency()`.
- Output/evaluation: `write_intermediates()`, `write_final_outputs()`, `plot_contact_map()`, `evaluate_refinements()`.

## File And Directory Audit

Keep for SCoRD:

- `README.md`
- `SCoRD_workflow.md`
- `prepare_scord_input_table.py`
- `generate_sparse_contact_csvs.py`
- `refine_antismash_boundaries.py`
- `per_domain_refinement.py`
- `boundary_refinement_utils.py`
- `visualization_utils.py`
- `find_bad_antismash_boundaries.py`
- `plot_bad_boundary_examples.py`
- `tests/test_boundary_refinement_utils.py`
- `data/boundary_processing_seqs.csv`
- `data/boundary_processing_seqs_sample.csv`
- `extracted_pdb_files/`
- `contact_lists_any_atom_5A/`

Can be deleted for a SCoRD-only handoff if regenerated outputs and exploratory
provenance are not needed:

- `__pycache__/`
- `tmp_*` directories and `tmp_boundary_processing_seqs_20.csv`
- `refined_boundary_output/`
- `split_pdb_output/`
- `split_pdb_output.zip`
- `pdb_by_domain_architecture/`
- `foldmason_by_domain_architecture/`
- `chainA_alignments_json/`
- `chainA_alignments_pdbs/`
- `OpenFoldStructures/`
- `UniDoc/`
- `UniDoc_struct.obj`
- `figures/`
- FASTA/MSA artifacts such as `fragments_coreonly.fasta`, `ks_at_raw.fasta`, and `ks_at_alignment.fasta`
- UniDoc/Namil/Foldmason notebooks and output CSVs
- viewer/app experiments such as `api.py`, `app.js`, `annotate_tool.html`, `webapp_simple.html`, and `ngl_domain_contact_viewer.html`
- preprocessing scripts not needed after the new setup scripts, such as `split_chains.py`, `split_domains_to_csv.py`, and `split_pdb_by_fragment_annotations.py`

Do not delete upstream files if the goal is to reproduce every thesis figure or
all raw-data preparation, rather than only the SCoRD workflow.

## Dependency Note

`environment.yaml` is Foldmason-oriented and is not a complete SCoRD
environment. A SCoRD handoff should add a dedicated `requirements.txt` or conda
environment with `pandas`, `numpy`, `biopython`, `matplotlib`, `seaborn`, and
`pytest`.
