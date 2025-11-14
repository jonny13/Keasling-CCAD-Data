from flask import Flask, jsonify, Response
from flask_cors import CORS
import json

app = Flask(__name__)
CORS(app) 

# --- Amino Acid Code Mapping ---
AMINO_ACID_MAP = {
    'A': 'ALA', 'R': 'ARG', 'N': 'ASN', 'D': 'ASP', 'C': 'CYS', 'Q': 'GLN', 
    'E': 'GLU', 'G': 'GLY', 'H': 'HIS', 'I': 'ILE', 'L': 'LEU', 'K': 'LYS', 
    'M': 'MET', 'F': 'PHE', 'P': 'PRO', 'S': 'SER', 'T': 'THR', 'W': 'TRP', 
    'Y': 'TYR', 'V': 'VAL'
}

def create_pdb_string(entry, scores):
    """Generates a PDB format string from entry data."""
    pdb_lines = []
    aa_seq = entry.get("aa", "")
    ca_coords_str = entry.get("ca", "")
    coords = [float(c) for c in ca_coords_str.split(',') if c]
    atom_index = 1
    residue_index = 0

    for i in range(len(aa_seq)):
        if aa_seq[i] != '-':
            residue_index += 1
            coord_start = (residue_index - 1) * 3
            if coord_start + 2 < len(coords):
                x, y, z = coords[coord_start:coord_start+3]
                b_factor = scores[i] # B-factor is the raw 0-1 score
                res_name = AMINO_ACID_MAP.get(aa_seq[i], "UNK")
                
                pdb_line = (
                    f"ATOM  {atom_index:5d}  CA  {res_name} A{residue_index:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{b_factor:6.2f}           C  "
                )
                pdb_lines.append(pdb_line)
                atom_index += 1
            
    return "\n".join(pdb_lines)

@app.route('/api/protein-metadata')
def get_protein_metadata():
    """Serves basic info about the protein."""
    try:
        with open('ACPRL_alignment.json', 'r') as f:
            data = json.load(f)
        return jsonify({"name": data["entries"][0].get("name")})
    except FileNotFoundError:
        return jsonify({"error": "ACPRL_alignment.json not found"}), 404

@app.route('/api/pdb')
def get_pdb_file():
    """Generates and serves the PDB file content."""
    try:
        with open('ACPRL_alignment.json', 'r') as f:
            data = json.load(f)
        
        pdb_content = create_pdb_string(data["entries"][0], data["scores"])
        return Response(pdb_content, mimetype='text/plain')
    except FileNotFoundError:
        return jsonify({"error": "ACPRL_alignment.json not found"}), 404

if __name__ == '__main__':
    app.run(debug=True, port=5001)