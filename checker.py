from pathlib import Path
import ast
import csv
import re

csv_path = Path("fragments_for_splitting_COREONLY.csv")
pdb_dir = Path("extracted_pdb_files")
out_dir = Path("split_pdb_output")

MODEL_SUFFIX_RE = re.compile(r"^(?P<base>.+)_model_\d+\.pdb$", re.IGNORECASE)
OUT_RE = re.compile(r"^(?P<stem>.+)_(?P<label>[^_]+)_(?P<start>\d{4})-(?P<stop>\d{4})\.pdb$", re.IGNORECASE)

def normalize_pdb_name(name: str) -> str:
    lowered = name.strip().lower()
    m = MODEL_SUFFIX_RE.match(lowered)
    if m:
        return f"{m.group('base')}.pdb"
    return lowered

def parse_resseq(line: str):
    if not line.startswith(("ATOM", "HETATM")):
        return None
    field = line[22:26].strip() if len(line) >= 26 else ""
    if not field:
        return None
    try:
        return int(field)
    except ValueError:
        return None

def load_annotations():
    by_pdb = {}
    with csv_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            pdb_name = (row.get("pdb_filename") or "").strip()
            raw = row.get("fragment_domain_annotations_parsed") or ""
            if not pdb_name or not raw.strip():
                continue
            try:
                parsed = ast.literal_eval(raw)
            except Exception:
                continue
            if not isinstance(parsed, list):
                continue
            key = normalize_pdb_name(pdb_name)
            if key in by_pdb:
                continue
            cleaned = []
            for item in parsed:
                if not isinstance(item, dict):
                    continue
                label = str(item.get("type", "domain"))
                start = int(item["start"])
                stop = int(item.get("stop", item.get("end")))
                cleaned.append((label, start, stop))
            if cleaned:
                by_pdb[key] = cleaned
    return by_pdb

def source_pdb_map():
    out = {}
    for p in pdb_dir.glob("*.pdb"):
        out[normalize_pdb_name(p.name)] = p
    return out

def residues_in_file(path: Path):
    vals = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        r = parse_resseq(line)
        if r is not None:
            vals.append(r)
    return vals

ann = load_annotations()
src = source_pdb_map()

errors = []
checked = 0
expected = 0

for norm_name, ranges in ann.items():
    src_path = src.get(norm_name)
    if not src_path:
        continue
    expected += len(ranges)
    for label, start, stop in ranges:
        out_path = out_dir / label / f"{src_path.stem}_{label}_{start:04d}-{stop:04d}.pdb"
        if not out_path.exists():
            errors.append(f"MISSING: {out_path}")
            continue

        checked += 1
        residues = residues_in_file(out_path)
        if not residues:
            errors.append(f"EMPTY: {out_path}")
            continue

        if min(residues) < start or max(residues) > stop:
            errors.append(
                f"RANGE ERROR: {out_path} contains residues {min(residues)}-{max(residues)} but filename says {start}-{stop}"
            )

        if out_path.parent.name != label:
            errors.append(f"FOLDER ERROR: {out_path} is in wrong folder")

print(f"Expected outputs from matched CSV/source pairs: {expected}")
print(f"Checked existing outputs: {checked}")
print(f"Errors found: {len(errors)}")

for e in errors[:100]:
    print(e)

if len(errors) > 100:
    print(f"... plus {len(errors) - 100} more")
