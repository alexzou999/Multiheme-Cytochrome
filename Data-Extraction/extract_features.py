import os
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist

# 24 conjugated porphyrin ring atoms (excludes propionate & thioether side chains)
PORPHYRIN_ATOMS = {
    "NA", "NB", "NC", "ND",
    "CHA", "CHB", "CHC", "CHD",
    "C1A", "C2A", "C3A", "C4A",
    "C1B", "C2B", "C3B", "C4B",
    "C1C", "C2C", "C3C", "C4C",
    "C1D", "C2D", "C3D", "C4D",
}

PDB_MAP = {
    "6EF8": ("OmcS", "./pdb_data/pdb6ef8.ent"),
    "8D9M": ("OmcZ_8D9M", "./pdb_data/pdb8d9m.ent"),
    "7LQ5": ("OmcZ_7LQ5", "./pdb_data/pdb7lq5.ent"),
    "7TFS": ("OmcE", "./pdb_data/pdb7tfs.ent"),
}


def get_heme_plane_normal(coords: np.ndarray) -> np.ndarray:
    """Fit a plane to porphyrin ring coordinates via SVD and return its unit normal."""
    centered = coords - coords.mean(axis=0)
    _, _, vt = np.linalg.svd(centered)
    return vt[-1]  # Normal vector corresponds to smallest singular value


def moser_dutton_log_ket(r_edge: float, delta_g: float = 0.0, lam: float = 0.7) -> float:
    """Baseline Moser-Dutton electron hopping rate (log10 s^-1)."""
    return 13.0 - 0.6 * (r_edge - 3.6) - 3.1 * ((delta_g + lam) ** 2) / lam


parser = PDBParser(QUIET=True)
rows = []

for pdb_id, (protein_label, filepath) in PDB_MAP.items():
    if not os.path.exists(filepath):
        print(f"Skipping {pdb_id}: file not found at {filepath}")
        continue

    structure = parser.get_structure(pdb_id, filepath)
    model = structure[0]  # First model

    # 1. Extract all HEC (Heme C) cofactors
    hemes = []
    for chain in model:
        for res in chain:
            if res.get_resname().strip() == "HEC":
                if "FE" not in res:
                    continue
                fe_coord = res["FE"].get_coord()
                ring_coords = np.array([
                    atom.get_coord()
                    for atom in res
                    if atom.get_name().strip() in PORPHYRIN_ATOMS
                ])
                if len(ring_coords) < 12:
                    continue  # Skip incomplete heme records

                hemes.append({
                    "chain": chain.id,
                    "res_id": res.id[1],
                    "fe": fe_coord,
                    "ring": ring_coords,
                    "normal": get_heme_plane_normal(ring_coords),
                })

    # 2. Compute pairwise geometry for adjacent hemes (r_edge <= 12.0 A)
    for i in range(len(hemes)):
        for j in range(i + 1, len(hemes)):
            h1, h2 = hemes[i], hemes[j]

            r_fe = float(np.linalg.norm(h1["fe"] - h2["fe"]))
            r_edge = float(cdist(h1["ring"], h2["ring"]).min())

            if r_edge > 12.0:
                continue  # Ignore non-adjacent heme pairs

            cos_theta = np.clip(abs(np.dot(h1["normal"], h2["normal"])), 0.0, 1.0)
            angle_deg = float(np.degrees(np.arccos(cos_theta)))
            stacking = "parallel" if angle_deg < 45.0 else "T-stacked"
            hop_type = "intra-chain" if h1["chain"] == h2["chain"] else "inter-chain"

            rows.append({
                "pdb_id": pdb_id,
                "protein": protein_label,
                "chain_1": h1["chain"],
                "heme_1": h1["res_id"],
                "chain_2": h2["chain"],
                "heme_2": h2["res_id"],
                "hop_type": hop_type,
                "r_fe_A": round(r_fe, 3),
                "r_edge_A": round(r_edge, 3),
                "stacking_angle_deg": round(angle_deg, 2),
                "stacking_type": stacking,
                "log_k_et": round(moser_dutton_log_ket(r_edge), 3),
            })

df = pd.DataFrame(rows)
df.to_csv("heme_pairs.csv", index=False)

print(f"Saved {len(df)} adjacent heme pairs to heme_pairs.csv\n")
print(df.groupby(["pdb_id", "protein", "stacking_type"])[["r_edge_A", "log_k_et"]].agg(["count", "mean"]))
