import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf

# ==============================================================================
# 1. LOAD, FILTER TO NEAREST-NEIGHBOR HOPS (<= 7.0 Å), & DEDUPLICATE SYMMETRY
# ==============================================================================
df_raw = pd.read_csv("heme_pairs.csv")
df_nn = df_raw[df_raw["r_edge_A"] <= 7.0].copy()

# Canonicalize heme pair IDs so symmetry-equivalent copies across helical chains
# (including reversed inter-chain pairs like 505-506 vs. 506-505) collapse once.
df_nn["heme_pair"] = df_nn.apply(
    lambda r: f"{min(int(r['heme_1']), int(r['heme_2']))}-{max(int(r['heme_1']), int(r['heme_2']))}",
    axis=1,
)

df = (
    df_nn.groupby(["pdb_id", "protein", "heme_pair", "hop_type", "stacking_type"], as_index=False)
    .agg(
        r_edge_A=("r_edge_A", "mean"),
        r_fe_A=("r_fe_A", "mean"),
        stacking_angle_deg=("stacking_angle_deg", "mean"),
        log_k_et=("log_k_et", "mean"),
        n_symmetry_copies=("r_edge_A", "size"),
    )
)

print(f"Total adjacent pairs loaded (<= 12.0 Å): {len(df_raw)}")
print(f"Raw nearest-neighbor rows (<= 7.0 Å):    {len(df_nn)}")
print(f"Unique subunit hops (deduplicated):      {len(df)}\n")

# ==============================================================================
# 2. INTER-LAB OmcZ REPRODUCIBILITY (8D9M vs. 7LQ5, UNIQUE HOPS)
# ==============================================================================
omcz_8d9m = df[df["pdb_id"] == "8D9M"]
omcz_7lq5 = df[df["pdb_id"] == "7LQ5"]

f_pool, p_pool = stats.f_oneway(omcz_8d9m["r_edge_A"], omcz_7lq5["r_edge_A"])
lev_stat, p_levene = stats.levene(omcz_8d9m["r_edge_A"], omcz_7lq5["r_edge_A"])

print("--- Inter-Lab OmcZ Reproducibility (Unique Subunit Hops) ---")
print(f"8D9M pooled mean: {omcz_8d9m['r_edge_A'].mean():.3f} Å (SD = {omcz_8d9m['r_edge_A'].std():.3f}, n = {len(omcz_8d9m)})")
print(f"7LQ5 pooled mean: {omcz_7lq5['r_edge_A'].mean():.3f} Å (SD = {omcz_7lq5['r_edge_A'].std():.3f}, n = {len(omcz_7lq5)})")
print(f"Pooled ANOVA:     F = {f_pool:.3f}, p = {p_pool:.4f}")
print(f"Levene Variance:  W = {lev_stat:.3f}, p = {p_levene:.4f}")

strat_p = {}
for stype in ["parallel", "T-stacked"]:
    a = omcz_8d9m[omcz_8d9m["stacking_type"] == stype]["r_edge_A"]
    b = omcz_7lq5[omcz_7lq5["stacking_type"] == stype]["r_edge_A"]
    t_stat, p_welch = stats.ttest_ind(a, b, equal_var=False)
    strat_p[stype] = p_welch
    print(
        f"Stratified {stype:9s}: 8D9M = {a.mean():.3f} Å (n={len(a)}) vs. "
        f"7LQ5 = {b.mean():.3f} Å (n={len(b)}) | Welch t = {t_stat:.3f}, p = {p_welch:.4f}"
    )

# ==============================================================================
# 3. TWO-WAY FACTORIAL OLS & TYPE II ANOVA (Protein x Stacking Geometry)
# ==============================================================================
model = smf.ols("r_edge_A ~ C(protein) * C(stacking_type)", data=df).fit()

print("\n--- Two-Way Factorial OLS Summary (Unique Hops, n = 24) ---")
print(model.summary())

print("\n--- Type II ANOVA Table (Unique Hops) ---")
print(sm.stats.anova_lm(model, typ=2))

# Summary table & baseline Moser-Dutton bottleneck rate ratios vs. OmcS
summary = (
    df.groupby(["protein", "stacking_type"])["r_edge_A"]
    .agg(["count", "mean", "std", "sem"])
    .reset_index()
)
print("\n--- Mean Edge-to-Edge Spacing by Structure & Stacking Type ---")
print(summary.to_string(index=False))

omcs_t = df[(df["protein"] == "OmcS") & (df["stacking_type"] == "T-stacked")]["r_edge_A"].mean()
print("\n--- Baseline Moser-Dutton T-Stacked Rate Ratios vs. OmcS (beta = 1.38 Å^-1) ---")
for prot in ["OmcZ_8D9M", "OmcZ_7LQ5", "OmcE"]:
    prot_t = df[(df["protein"] == prot) & (df["stacking_type"] == "T-stacked")]["r_edge_A"].mean()
    delta_r = omcs_t - prot_t
    ratio = 10 ** (0.6 * delta_r)
    print(f"OmcS ({omcs_t:.3f} Å) vs. {prot:9s} ({prot_t:.3f} Å): delta_r = {delta_r:.3f} Å -> {ratio:.2f}x")

# ==============================================================================
# 4. TWO-PANEL VISUALIZATION (Unique Hops Distribution + Factorial Interaction)
# ==============================================================================
plt.rcParams.update({
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.2), dpi=150)

protein_order = [p for p in ["OmcS", "OmcZ_8D9M", "OmcZ_7LQ5", "OmcE"] if p in df["protein"].unique()]
colors = ["#4C72B0", "#DD8452", "#55A868", "#C44E52"]

# --- Panel A: Unique Subunit Heme Spacing Distribution ---
box_data = [df[df["protein"] == p]["r_edge_A"].values for p in protein_order]
bp = ax1.boxplot(
    box_data,
    positions=range(len(protein_order)),
    widths=0.48,
    patch_artist=True,
    showfliers=False,
    medianprops=dict(color="black", linewidth=1.5),
)
for patch, color in zip(bp["boxes"], colors):
    patch.set_facecolor(color)
    patch.set_alpha(0.28)

rng = np.random.default_rng(42)
marker_map = {"parallel": "o", "T-stacked": "s"}
for i, (prot, color) in enumerate(zip(protein_order, colors)):
    sub = df[df["protein"] == prot]
    for stype, marker in marker_map.items():
        vals = sub[sub["stacking_type"] == stype]["r_edge_A"].values
        jitter = rng.normal(0, 0.055, size=len(vals))
        ax1.scatter(
            np.full_like(vals, i, dtype=float) + jitter,
            vals,
            color=color,
            marker=marker,
            edgecolor="black",
            linewidth=0.5,
            alpha=0.9,
            s=42,
            zorder=3,
        )

# Place marker-shape legend cleanly along the bottom margin with zero point overlap
for stype, marker in marker_map.items():
    ax1.scatter([], [], color="gray", marker=marker, edgecolor="black", linewidth=0.5, s=42, label=stype)
ax1.legend(
    title="Hop Geometry",
    frameon=False,
    loc="lower center",
    ncol=2,
    fontsize=9,
    title_fontsize=9,
    columnspacing=1.2,
    handletextpad=0.4,
)

ax1.set_xticks(range(len(protein_order)))
ax1.set_xticklabels(
    [f"{p}\n(n={len(df[df['protein'] == p])})" for p in protein_order]
)
ax1.set_ylabel("Edge-to-Edge Distance, $r_{edge}$ (Å)")
ax1.set_title("A. Unique Subunit Heme Spacing (Deduplicated)")
ax1.grid(axis="y", linestyle=":", alpha=0.6)

# Annotate Stratified Inter-Lab OmcZ Reproducibility
if "OmcZ_8D9M" in protein_order and "OmcZ_7LQ5" in protein_order:
    i1, i2 = protein_order.index("OmcZ_8D9M"), protein_order.index("OmcZ_7LQ5")
    y_max = max(omcz_8d9m["r_edge_A"].max(), omcz_7lq5["r_edge_A"].max()) + 0.35
    ax1.plot([i1, i1, i2, i2], [y_max - 0.1, y_max, y_max, y_max - 0.1], color="black", lw=1.1)
    ax1.text(
        (i1 + i2) / 2,
        y_max + 0.07,
        f"Inter-lab Welch p:\nparallel = {strat_p['parallel']:.2f}, T-stacked = {strat_p['T-stacked']:.2f}",
        ha="center",
        va="bottom",
        fontsize=8.5,
    )
    ax1.set_ylim(3.05, max(df["r_edge_A"].max() + 0.35, y_max + 0.65))

# --- Panel B: Two-Way Factorial Interaction Plot ---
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
ax2.set_title("B. Factorial Interaction: Protein × Stacking Geometry")
ax2.legend(title="Stacking Type", frameon=False, loc="center right")
ax2.grid(axis="y", linestyle=":", alpha=0.6)
ax2.set_ylim(3.5, 6.6)

plt.tight_layout()
plt.savefig("conductivity_analysis.png", dpi=150)
plt.close()
print("\nSaved clean two-panel chart to conductivity_analysis.png")