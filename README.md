Statistical analysis of multi-heme cytochrome cryo-EM structures (**OmcS**, **OmcZ**, and **OmcE**) from *Geobacter sulfurreducens*. Using classical **Design of Experiments (DoE)** and **Statistical Process Control (SPC)**—without machine learning—this project quantifies how heme stacking geometry and protein architecture control nearest-neighbor edge-to-edge spacing ($r_{\text{edge}}$), the primary geometric driver of electron hopping rates.

![Nearest-neighbor heme spacing and DoE interaction plot](Analyze-Conductivity/conductivity_analysis.png)
*Nearest-neighbor heme edge-to-edge distances across OmcS, OmcZ, and OmcE. Panel A confirms inter-lab OmcZ consistency (p = 0.550); Panel B shows OmcZ narrows T-stacked spacing compared to OmcS.*

---

## Key Findings

* **Inter-Lab Reproducibility (Gage R&R Proxy):** Comparing two independent cryo-EM reconstructions of OmcZ (`8D9M` vs. `7LQ5`) shows no statistically significant difference in mean nearest-neighbor spacing (4.797 Å vs. 4.620 Å; one-way ANOVA *F* = 0.365, *p* = 0.5504) or variance (Levene's *W* = 1.563, *p* = 0.2215), validating measurement consistency across labs.
* **Geometric DoE (74 Nearest-Neighbor Hops, $r_{\text{edge}} \le 7.0\text{ Å}$):** A two-factor OLS model (`r_edge ~ protein * stacking_type`) explains **93.3%** of the variance in heme spacing ($R^2 = 0.933$, Adjusted $R^2 = 0.926$, $F = 131.2$, $p = 3.36 \times 10^{-36}$):
  * **Stacking Geometry** is the dominant factor ($F = 779.83$, $p = 2.83 \times 10^{-38}$).
  * **Protein × Stacking Interaction** is highly significant ($F = 20.80$, $p = 1.34 \times 10^{-9}$).
  * **Protein Architecture** is also significant ($F = 10.25$, $p = 1.26 \times 10^{-5}$).
* **Shrinking the T-Stacked Bottleneck:** Parallel-stacked hemes pack tightly across all structures (~3.85–4.21 Å). However, OmcZ pulls its wider, rate-limiting **T-stacked** hops **0.62–0.98 Å closer** than OmcS (5.26–5.62 Å vs. 6.24 Å). Under a baseline Moser–Dutton model (holding driving force $\Delta G^\circ$ and reorganization energy $\lambda$ constant), closing this gap corresponds to an estimated **2.4× to 3.9×** increase in bottleneck hopping rate.

| Protein (PDB ID) | Parallel Mean $r_{\text{edge}}$ | T-Stacked Mean $r_{\text{edge}}$ |
| :--- | :---: | :---: |
| **OmcS** (`6EF8`) | 4.11 Å | 6.24 Å |
| **OmcZ** (`8D9M`) | 4.18 Å | 5.62 Å |
| **OmcZ** (`7LQ5`) | 4.21 Å | 5.26 Å |

---

## Repository Structure

```text
├── Data-Extraction/
│   └── extract_features.py        # Parses PDB files, computes porphyrin planes, r_edge, and stacking angles
├── Analyze-Conductivity/
│   ├── analyze_conductivity.py    # Runs inter-lab ANOVA/Levene tests, Geometric DoE, and generates figures
│   └── conductivity_analysis.png  # Two-panel summary figure
├── requirements.txt               # Python dependencies
└── README.md
---

## Data Sources

All 3D atomic coordinates were obtained from the [RCSB Protein Data Bank](https://www.rcsb.org/):

| PDB ID | Protein | Role in Study |
| :--- | :--- | :--- |
| **6EF8** | OmcS (*G. sulfurreducens*) | Baseline multi-heme nanowire (6 hemes/subunit) |
| **8D9M** | OmcZ (*G. sulfurreducens*) | High-conductivity branched nanowire (8 hemes/subunit) |
| **7LQ5** | OmcZ (*G. sulfurreducens* PCA) | Independent cryo-EM structure for inter-lab variance check |
| **7TFS** | OmcE (*G. sulfurreducens*) | Comparative glycosylated nanowire (4 hemes/subunit) |
