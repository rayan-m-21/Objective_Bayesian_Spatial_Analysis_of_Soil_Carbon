"""
Covariate selection EDA for spatial SOC model.

Step 1 — Marginal screening: correlations + Kruskal-Wallis
Step 2 — Partial regression: OLS residuals by land use + F-test
Step 3 — Variogram of residuals: compares spatial structure left after each model
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from scipy.spatial.distance import pdist
import statsmodels.formula.api as smf
import statsmodels.api as sm

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
CSV_PATH = os.path.join(THIS_DIR, "..", "data", "measured_soil_data_filled.csv")

# ── Load and clean ─────────────────────────────────────────────────────────────
df = pd.read_csv(CSV_PATH)
df["landuse"] = df["landuse"].replace("X", "F")  # single unknown point → Forest
df = df.dropna(subset=["soc", "lat", "long", "elevation", "landuse"])

LAND_USE_LABELS = {"F": "Forest", "W": "Wetland", "P": "Pasture"}
lu_order = sorted(df["landuse"].unique())


# ── Helpers ────────────────────────────────────────────────────────────────────
def empirical_variogram(lon, lat, z, n_bins=15, max_dist_pct=50):
    """Empirical variogram with distances converted to km."""
    lat_rad = np.radians(np.mean(lat))
    coords_km = np.column_stack([
        lon * np.cos(lat_rad) * 111.32,
        lat * 111.32,
    ])
    dists = pdist(coords_km)
    z_arr = np.asarray(z, dtype=float)
    idx = np.triu_indices(len(z_arr), k=1)
    semivar = 0.5 * (z_arr[idx[0]] - z_arr[idx[1]]) ** 2

    max_dist = np.percentile(dists, max_dist_pct)
    bins = np.linspace(0, max_dist, n_bins + 1)
    centers = (bins[:-1] + bins[1:]) / 2
    gamma = np.full(n_bins, np.nan)
    for i in range(n_bins):
        mask = (dists >= bins[i]) & (dists < bins[i + 1])
        if mask.sum() >= 5:
            gamma[i] = semivar[mask].mean()
    return centers, gamma


# ══════════════════════════════════════════════════════════════════════════════
# STEP 1 — Marginal screening
# ══════════════════════════════════════════════════════════════════════════════
print("=" * 65)
print("STEP 1: MARGINAL SCREENING")
print("=" * 65)

continuous = {"Longitude": "long", "Latitude": "lat", "Elevation": "elevation"}
print(f"\n{'Covariate':<12} {'Pearson r':>10} {'p':>8}   {'Spearman r':>11} {'p':>8}")
corr_results = {}
for name, col in continuous.items():
    pr, pp = stats.pearsonr(df[col], df["soc"])
    sr, sp = stats.spearmanr(df[col], df["soc"])
    corr_results[name] = (pr, pp, sr, sp)
    print(f"{name:<12} {pr:>10.3f} {pp:>8.4f}   {sr:>11.3f} {sp:>8.4f}")

groups = [df[df["landuse"] == lu]["soc"].values for lu in lu_order]
kw_stat, kw_p = stats.kruskal(*groups)
print(f"\nKruskal-Wallis (land use): H = {kw_stat:.3f}, p = {kw_p:.4f}")

# ── Figure 1 ──────────────────────────────────────────────────────────────────
fig1, axes1 = plt.subplots(2, 2, figsize=(12, 9))
fig1.suptitle("Step 1: Marginal relationships with SOC", fontsize=13, fontweight="bold")

for ax, (name, col) in zip(axes1.flat, continuous.items()):
    ax.scatter(df[col], df["soc"], alpha=0.35, s=14, c="steelblue")
    m, b, *_ = stats.linregress(df[col], df["soc"])
    xline = np.linspace(df[col].min(), df[col].max(), 200)
    ax.plot(xline, m * xline + b, color="crimson", linewidth=1.5)
    pr, pp = corr_results[name][:2]
    ax.set_xlabel(name)
    ax.set_ylabel("SOC")
    ax.set_title(f"SOC vs {name}  (r = {pr:.2f}, p = {pp:.3f})")

ax_box = axes1[1, 1]
ax_box.boxplot(groups, labels=[LAND_USE_LABELS.get(lu, lu) for lu in lu_order],
               patch_artist=True,
               boxprops=dict(facecolor="steelblue", alpha=0.5))
ax_box.set_ylabel("SOC")
ax_box.set_title(f"SOC by land use\n(KW: H = {kw_stat:.2f}, p = {kw_p:.3f})")

plt.tight_layout()
plt.savefig(os.path.join(THIS_DIR, "..", "results", "eda_step1_marginal.png"), dpi=150, bbox_inches="tight")
print("\nSaved: eda_step1_marginal.png")


# ══════════════════════════════════════════════════════════════════════════════
# STEP 2 — Partial regression
# ══════════════════════════════════════════════════════════════════════════════
print("\n" + "=" * 65)
print("STEP 2: PARTIAL REGRESSION (OLS)")
print("=" * 65)

model_full   = smf.ols("soc ~ lat + long + elevation + C(landuse)", data=df).fit()
model_no_lu  = smf.ols("soc ~ lat + long + elevation",              data=df).fit()

print(model_full.summary())

ftest = sm.stats.anova_lm(model_no_lu, model_full)
print("\nF-test — with vs without land use (after lat, lon, elevation):")
print(ftest.to_string())

df["resid_no_lu"] = model_no_lu.resid
df["resid_full"]  = model_full.resid

# ── Figure 2 ──────────────────────────────────────────────────────────────────
fig2, axes2 = plt.subplots(1, 2, figsize=(12, 5))
fig2.suptitle("Step 2: OLS residuals by land use", fontsize=13, fontweight="bold")

titles = [
    "Spatial model only\n(lat + lon + elevation)",
    "Full model\n(lat + lon + elevation + land use)",
]
resid_cols = ["resid_no_lu", "resid_full"]

for ax, col, title in zip(axes2, resid_cols, titles):
    group_resids = [df[df["landuse"] == lu][col].values for lu in lu_order]
    bp = ax.boxplot(group_resids,
                    labels=[LAND_USE_LABELS.get(lu, lu) for lu in lu_order],
                    patch_artist=True,
                    boxprops=dict(facecolor="steelblue", alpha=0.5))
    ax.axhline(0, color="crimson", linestyle="--", linewidth=1.2)
    ax.set_ylabel("OLS residual")
    ax.set_title(title)

plt.tight_layout()
plt.savefig(os.path.join(THIS_DIR, "..", "results", "eda_step2_residuals.png"), dpi=150, bbox_inches="tight")
print("\nSaved: eda_step2_residuals.png")


# ══════════════════════════════════════════════════════════════════════════════
# STEP 3 — Variogram of residuals
# ══════════════════════════════════════════════════════════════════════════════
print("\n" + "=" * 65)
print("STEP 3: VARIOGRAM OF RESIDUALS")
print("=" * 65)

model_null    = smf.ols("soc ~ 1",                      data=df).fit()
model_spatial = smf.ols("soc ~ lat + long",              data=df).fit()

df["resid_null"]    = model_null.resid
df["resid_spatial"] = model_spatial.resid

vario_specs = [
    ("resid_null",    "Null (intercept only)",              "gray"),
    ("resid_spatial", "lat + lon",                          "mediumseagreen"),
    ("resid_no_lu",   "lat + lon + elevation",              "steelblue"),
    ("resid_full",    "lat + lon + elevation + land use",   "darkorange"),
]

fig3, ax3 = plt.subplots(figsize=(9, 5))
for col, label, color in vario_specs:
    centers, gamma = empirical_variogram(df["long"], df["lat"], df[col])
    valid = ~np.isnan(gamma)
    ax3.plot(centers[valid], gamma[valid], marker="o", markersize=5,
             linewidth=1.6, label=label, color=color)

ax3.set_xlabel("Lag distance (km)")
ax3.set_ylabel("Semivariance")
ax3.set_title(
    "Step 3: Empirical variograms of OLS residuals\n"
    "Lower sill = covariate set explains more spatial variance"
)
ax3.legend(fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(THIS_DIR, "..", "results", "eda_step3_variograms.png"), dpi=150, bbox_inches="tight")
print("Saved: eda_step3_variograms.png")

plt.show()

# ── Summary ───────────────────────────────────────────────────────────────────
print("\n" + "=" * 65)
print("SUMMARY")
print("=" * 65)
ftest_p = ftest["Pr(>F)"].iloc[1]
for name, (pr, pp, sr, sp) in corr_results.items():
    sig = "**significant**" if pp < 0.05 else "not significant"
    print(f"  {name:<12}: r = {pr:.2f} ({sig}, p = {pp:.4f})")
print(f"  Land use    : KW p = {kw_p:.4f}, partial F-test p = {ftest_p:.4f}")
