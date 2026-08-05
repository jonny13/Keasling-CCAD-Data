import ast
import csv
from pathlib import Path

import pandas as pd


INPUT_CSV = Path("fragments_for_splitting_COREONLY.csv")
OUTPUT_CSV = Path("CCAD_domains.csv")


def parse_domain_annotations(value):
    if pd.isna(value):
        return []
    if isinstance(value, str):
        value = ast.literal_eval(value)
    return value


def split_sequence_by_domains(sequence, domain_annotations):
    rows = []
    for domain in domain_annotations:
        start = int(domain["start"])
        stop = int(domain["stop"])
        domain_label = str(domain["type"])

        # Domain coordinates are 1-based and inclusive.
        domain_seq = sequence[start - 1 : stop]
        rows.append(
            {
                "domain_seq": domain_seq,
                "domain_label": domain_label,
                "pdb_filename": None,
            }
        )
    return rows


def main():
    df = pd.read_csv(INPUT_CSV)

    output_rows = []
    for _, row in df.iterrows():
        sequence = row["fragment_sequence"]
        pdb_filename = row["pdb_filename"]
        domain_annotations = parse_domain_annotations(
            row["fragment_domain_annotations_parsed"]
        )

        for domain_row in split_sequence_by_domains(sequence, domain_annotations):
            domain_row["pdb_filename"] = pdb_filename
            output_rows.append(domain_row)

    output_df = pd.DataFrame(
        output_rows, columns=["domain_seq", "domain_label", "pdb_filename"]
    )
    output_df.to_csv(OUTPUT_CSV, index=False, quoting=csv.QUOTE_MINIMAL)

    print(f"Wrote {len(output_df)} domain rows to {OUTPUT_CSV}")


if __name__ == "__main__":
    main()
