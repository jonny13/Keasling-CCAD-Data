from Bio.PDB import PDBParser
from Bio.PDB.DSSP import DSSP
parser = PDBParser()
structure = parser.get_structure("sample", "sample_pdb\\fold_bgc0000001p1_abyb1_singlemodule_m0_core_model_0.pdb")
model = structure[0]
dssp = DSSP(model, "sample_pdb\\fold_bgc0000001p1_abyb1_singlemodule_m0_core_model_0.pdb")
# 4. Access data (e.g., secondary structure of the third residue)
a_key = list(dssp.keys())[2]
print(dssp[a_key])