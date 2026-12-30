# Multi-Heme Cytochrome Nanowire Geometry Analysis

Statistical analysis of multi-heme cytochrome cryo-EM structures (**OmcS**, **OmcZ**, and **OmcE**) from *Geobacter sulfurreducens*. Using classical two-way factorial ANOVA and stratified inter-lab variance testing in Python—without machine learning—this project quantifies how heme stacking geometry and protein architecture control nearest-neighbor edge-to-edge porphyrin spacing ($r_{\text{edge}}$), a primary geometric driver of electron hopping rates.

![Nearest-neighbor heme spacing and factorial interaction plot](Analyze-Conductivity/conductivity_analysis.png)

*Unique subunit heme edge-to-edge distances across OmcS, OmcZ (`8D9M` and `7LQ5`), and OmcE after deduplicating helical symmetry copies ($n = 24$ unique hops). Panel A separates parallel (circles) and T-stacked (squares) hops with stratified inter-lab Welch tests for OmcZ; Panel B highlights how OmcZ narrows wider T-stacked hops relative to OmcS.*

---

## Key Findings

* **Helical Symmetry Deduplication ($74 \rightarrow 24$ Unique Hops):** Filtering adjacent heme pairs to nearest-neighbor hops ($r_{\text{edge}} \le 7.0\ \text{\AA}$) yields 74 chain-level rows across the four PDB structures, which collapse to **24 unique subunit hops** once identical helical symmetry copies are averaged to avoid pseudoreplication.
* **Two-Way Factorial OLS (`r_edge_A ~ C(protein) * C(stacking_type)`, $n = 24$):** The model explains **88.7%** of the variance in nearest-neighbor spacing ($R^2 = 0.887$, Adjusted $R^2 = 0.837$, $F = 17.90$, $p = 1.84 \times 10^{-6}$):
  * **Stacking Geometry** is the dominant structural factor (Type II ANOVA $F = 105.62$, $p = 1.87 \times 10^{-8}$).
  * **Protein $\times$ Stacking Interaction** shows a suggestive trend ($F = 2.80$, $p = 0.073$) constrained by the small number of unique hops per monomer.
  * **Protein Architecture** alone is not statistically significant once stacking geometry is controlled ($F = 1.29$, $p = 0.312$).
* **Inter-Lab OmcZ Reproducibility (`8D9M` vs. `7LQ5`):** Comparing two independent cryo-EM reconstructions of OmcZ on unique hops shows close agreement for **parallel** hops ($4.18\ \text{\AA}$ vs. $4.20\ \text{\AA}$; Welch $t = -0.066$, $p = 0.951$) and a modest $0.36\ \text{\AA}$ inter-lab offset for **T-stacked** hops ($5.62\ \text{\AA}$ vs. $5.26\ \text{\AA}$; Welch $t = 1.824$, $p = 0.184$), with no statistically significant difference in pooled mean ($F = 0.248$, $p = 0.627$) or variance (Levene's $W = 0.881$, $p = 0.365$).
* **Narrowing the T-Stacked Bottleneck:** Parallel-stacked hemes pack tightly across all four structures ($3.85\text{--}4.20\ \text{\AA}$). However, OmcZ pulls its wider, rate-limiting **T-stacked** hops **$0.62\text{--}0.98\ \text{\AA}$ closer** than OmcS ($5.26\text{--}5.62\ \text{\AA}$ vs. $6.24\ \text{\AA}$). Under a baseline Moser–Dutton tunneling model ($\beta \approx 1.38\ \text{\AA}^{-1}$, holding driving force $\Delta G^\circ = 0\ \text{eV}$ and reorganization energy $\lambda = 0.7\ \text{eV}$ constant), closing this gap corresponds to an estimated **$2.4\times$ to $3.9\times$** increase in single-step bottleneck hopping rate ($1.7\times$ for OmcE).

| Protein (PDB ID) | Unique Hops ($n$) | Parallel Mean $r_{\text{edge}}$ ($n$) | T-Stacked Mean $r_{\text{edge}}$ ($n$) |
| :--- | :---: | :---: | :---: |
| **OmcS** (`6EF8`) | 6 | 4.12 Å (3) | 6.24 Å (3) |
| **OmcZ** (`8D9M`) | 7 | 4.18 Å (4) | 5.62 Å (3) |
| **OmcZ** (`7LQ5`) | 8 | 4.20 Å (5) | 5.26 Å (3) |
| **OmcE** (`7TFS`) | 3 | 3.85 Å (1) | 5.86 Å (2) |

---

## Methodological Notes & Limitations

* **Observational vs. Experimental Scope:** This is a retrospective observational analysis of published cryo-EM coordinates rather than an active Design of Experiments (DoE), applying a two-way factorial ANOVA framework to isolate main effects and interactions.
* **Asymmetric Unit Boundaries:** `6EF8` (7 chains) and `7LQ5` (3 chains) include multi-chain filament segments capturing inter-subunit parallel hops, whereas `8D9M` and `7TFS` are deposited as single monomers (`Chain A`) without inter-chain interfaces.
* **Stacking Angle Threshold:** Heme plane normals are computed via SVD across the 24 conjugated porphyrin macrocycle atoms (excluding propionate and thioether side chains), with a $45^\circ$ threshold separating parallel from T-stacked pairs. OmcZ's branched heme (`605–606` in `8D9M` at $40.9^\circ$; `306–307` in `7LQ5` at $42.5^\circ$) sits near this boundary, increasing variance in the OmcZ parallel group.
* **Transport Simplification:** The baseline Moser–Dutton ratio isolates purely geometric distance effects; full nanowire conductivity also depends on site redox potentials, reorganization energies, solvent exposure, and filament branching.

---

## Repository Structure

```text
.
├── Data-Extraction/
│   ├── Structures.py               # Downloads cryo-EM PDB files from RCSB
│   └── extract_features.py         # Parses HEC porphyrin rings, computes r_edge, angles, and log10(k_et)
├── Analyze-Conductivity/
│   ├── heme_pairs.csv              # Extracted adjacent heme pair dataset (r_edge <= 12.0 Å)
│   ├── protein_conductivity.py     # Deduplicates helical symmetry, runs ANOVA/Welch tests, saves figure
│   └── conductivity_analysis.png   # Two-panel summary visualization
├── requirements.txt                # Python dependencies
├── LICENSE                         # MIT License
└── README.md
```

---

## How to Run

```bash
pip install -r requirements.txt

# 1. (Optional) Re-download PDB structures and regenerate heme_pairs.csv
cd Data-Extraction
python Structures.py
python extract_features.py

# 2. Run statistical analysis and regenerate conductivity_analysis.png
cd ../Analyze-Conductivity
python protein_conductivity.py
```

---

## Data Sources

All 3D atomic coordinates were obtained from the [RCSB Protein Data Bank](https://www.rcsb.org/):

| PDB ID | Protein | Role in Study |
| :--- | :--- | :--- |
| **6EF8** | OmcS (*G. sulfurreducens*) | Baseline multi-heme nanowire (6 hemes/subunit, 7 chains) |
| **8D9M** | OmcZ (*G. sulfurreducens*) | High-conductivity branched nanowire (8 hemes/subunit, monomer) |
| **7LQ5** | OmcZ (*G. sulfurreducens*) | Independent cryo-EM structure for inter-lab reproducibility (3 chains) |
| **7TFS** | OmcE (*G. sulfurreducens*) | Comparative glycosylated nanowire (4 hemes/subunit, monomer) |
