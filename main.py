import os
from Bio.PDB import MMCIFParser, PDBIO
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm


input_folder = os.path.join(os.getcwd(), "extracted_cif_files/007")
output_folder = os.path.join(os.getcwd(), "extracted_pdb_files/007")

os.makedirs(output_folder, exist_ok=True)


def convert_file(filename):
    parser = MMCIFParser(QUIET=True)
    io = PDBIO()

    cif_path = os.path.join(input_folder, filename)
    pdb_id = os.path.splitext(filename)[0]
    pdb_path = os.path.join(output_folder, pdb_id + ".pdb")

    if os.path.exists(pdb_path):
        return f"Already converted {filename}"

    try:
        structure = parser.get_structure(pdb_id, cif_path)
        io.set_structure(structure)
        io.save(pdb_path)
        return f"Converted: {filename} → {pdb_id}.pdb"
    except Exception as e:
        return f"Failed to convert {filename}: {e}"


def chunked(iterable, size):
    for i in range(0, len(iterable), size):
        yield iterable[i:i + size]


def main():
    files = [f for f in os.listdir(input_folder) if f.endswith(".cif")]

    BATCH_SIZE = 50
    MAX_WORKERS = 4

    with tqdm(total=len(files), desc="Converting CIF → PDB", unit="file") as pbar:
        for batch in chunked(files, BATCH_SIZE):
            with ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
                futures = {executor.submit(convert_file, f): f for f in batch}
                for future in as_completed(futures):
                    print(future.result())
                    pbar.update(1)


if __name__ == "__main__":
    main()