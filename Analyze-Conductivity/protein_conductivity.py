import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf

# ==============================================================================
# 1. LOAD & FILTER TO TRUE NEAREST-NEIGHBOR HOPS (<= 7.0 Å)
# ==============================================================================
df_raw = pd.read_csv("heme_pairs.csv")
df = df_raw[df_raw["r_edge_A"] <= 7.0].copy()

print(f"Total pairs loaded: {len(df_raw)}")
print(f"Nearest-neighbor pairs (r_edge <= 7.0 Å): {len(df)}\n")

# ==============================================================================
# 2. INTER-LAB OmcZ COMPARISON (Gage R&R Proxy: 8D9M vs. 7LQ5)
# ==============================================================================
omcz_8d9m = df[df["pdb_id"] == "8D9M"]["r_edge_A"]
omcz_7lq5 = df[df["pdb_id"] == "7LQ5"]["r_edge_A"]

f_stat, p_val_anova = stats.f_oneway(omcz_8d9m, omcz_7lq5)
lev_stat, p_val_levene = stats.levene(omcz_8d9m, omcz_7lq5)

print("--- Inter-Lab OmcZ Comparison (Nearest-Neighbor Hops) ---")
print(f"8D9M mean r_edge: {omcz_8d9m.mean():.3f} Å (SD = {omcz_8d9m.std():.3f}, n = {len(omcz_8d9m)})")
print(f"7LQ5 mean r_edge: {omcz_7lq5.mean():.3f} Å (SD = {omcz_7lq5.std():.3f}, n = {len(omcz_7lq5)})")
print(f"One-way ANOVA:    F = {f_stat:.3f}, p = {p_val_anova:.4f}")
print(f"Levene Variance:  W = {lev_stat:.3f}, p = {p_val_levene:.4f}\n")

# ==============================================================================
# 3. GEOMETRIC DoE: Protein Architecture x Stacking Geometry -> r_edge_A
# ==============================================================================
doe_model = smf.ols("r_edge_A ~ C(protein) * C(stacking_type)", data=df).fit()

print("--- Geometric DoE: OLS Summary ---")
print(doe_model.summary())

print("\n--- Geometric DoE: Type II ANOVA Table ---")
print(sm.stats.anova_lm(doe_model, typ=2))

# ==============================================================================
# 4. CLEAN TWO-PANEL VISUALIZATION (Box/Strip Plot + DoE Interaction Plot)
# ==============================================================================
plt.rcParams.update({
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), dpi=150)

# Order proteins consistently
protein_order = [p for p in ["OmcS", "OmcZ_8D9M", "OmcZ_7LQ5", "OmcE"] if p in df["protein"].unique()]
colors = ["#4C72B0", "#DD8452", "#55A868", "#C44E52"]

# --- Panel A: Nearest-Neighbor r_edge Distribution & Inter-Lab Check ---
box_data = [df[df["protein"] == p]["r_edge_A"].values for p in protein_order]
bp = ax1.boxplot(
    box_data,
    positions=range(len(protein_order)),
    widths=0.5,
    patch_artist=True,
    showfliers=False,
    medianprops=dict(color="black", linewidth=1.5),
)
for patch, color in zip(bp["boxes"], colors):
    patch.set_facecolor(color)
    patch.set_alpha(0.35)

# Overlay jittered raw data points
rng = np.random.default_rng(42)
for i, (vals, color) in enumerate(zip(box_data, colors)):
    jitter = rng.normal(0, 0.06, size=len(vals))
    ax1.scatter(np.full_like(vals, i) + jitter, vals, color=color, alpha=0.85, s=28, zorder=3)

ax1.set_xticks(range(len(protein_order)))
ax1.set_xticklabels(protein_order)
ax1.set_ylabel("Edge-to-Edge Distance, $r_{edge}$ (Å)")
ax1.set_title("A. Nearest-Neighbor Heme Spacing by Structure")
ax1.grid(axis="y", linestyle=":", alpha=0.6)

# Annotate Inter-Lab OmcZ p-value if both are present
if "OmcZ_8D9M" in protein_order and "OmcZ_7LQ5" in protein_order:
    i1, i2 = protein_order.index("OmcZ_8D9M"), protein_order.index("OmcZ_7LQ5")
    y_max = max(omcz_8d9m.max(), omcz_7lq5.max()) + 0.35
    ax1.plot([i1, i1, i2, i2], [y_max - 0.1, y_max, y_max, y_max - 0.1], color="black", lw=1.1)
    ax1.text(
        (i1 + i2) / 2,
        y_max + 0.08,
        f"Inter-lab ANOVA p = {p_val_anova:.3f}",
        ha="center",
        va="bottom",
        fontsize=9,
    )
    ax1.set_ylim(top=y_max + 0.55)

# --- Panel B: DoE Interaction Plot (Protein x Stacking Type) ---
summary = (
    df.groupby(["protein", "stacking_type"])["r_edge_A"]
    .agg(["mean", "sem"])
    .reset_index()
)

stacking_styles = {
    "parallel": {"color": "#1f77b4", "marker": "o", "linestyle": "-"},
    "T-stacked": {"color": "#d62728", "marker": "s", "linestyle": "--"},
}

x_pos = {p: i for i, p in enumerate(protein_order)}

for stype, style in stacking_styles.items():
    sub = summary[summary["stacking_type"] == stype].copy()
    sub["x"] = sub["protein"].map(x_pos)
    sub = sub.sort_values("x")
    if not sub.empty:
        ax2.errorbar(
            sub["x"],
            sub["mean"],
            yerr=sub["sem"],
            label=stype,
            color=style["color"],
            marker=style["marker"],
            linestyle=style["linestyle"],
            linewidth=2,
            markersize=7,
            capsize=4,
        )

ax2.set_xticks(range(len(protein_order)))
ax2.set_xticklabels(protein_order)
ax2.set_ylabel("Mean $r_{edge}$ ± SE (Å)")
ax2.set_title("B. DoE Interaction: Protein × Stacking Geometry")
ax2.legend(title="Stacking Type", frameon=False)
ax2.grid(axis="y", linestyle=":", alpha=0.6)

plt.tight_layout()
plt.savefig("conductivity_analysis.png", dpi=150)
plt.close()
print("\nSaved clean two-panel chart to conductivity_analysis.png")
