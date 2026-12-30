from Bio.PDB import PDBList

pdb_ids = ["6EF8", "8D9M", "7LQ5", "7TFS"]
pdbl = PDBList()

for pdb_id in pdb_ids:
  pdbl.retrieve_pdb_file(pdb_id, pdir="./pdb_data", file_format="pdb")
