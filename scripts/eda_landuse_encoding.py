"""
Compare land use encodings for SOC model covariate selection.

Encodings tested (all on top of lat + lon + elevation):
  - None       : no land use term
  - 3-way      : F / W / P  (original, 2 dummies)
  - F vs rest  : Forest vs everything else  (1 dummy)
  - W vs rest  : Wetland vs everything else (1 dummy)

F-tests check whether the 3-way model is significantly better than
each binary encoding (since binary encodings are nested within 3-way).
AIC/BIC handle the different parameter counts.
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
import statsmodels.api as sm

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
CSV_PATH = os.path.join(THIS_DIR, "..", "data", "measured_soil_data_filled.csv")

df = pd.read_csv(CSV_PATH)
df["landuse"] = df["landuse"].replace("X", "F")
df = df.dropna(subset=["soc", "lat", "long", "elevation", "landuse"])

# ── Build encodings ────────────────────────────────────────────────────────────
df["lu_3way"]   = df["landuse"]                                       # F / W / P
df["lu_fvrest"] = df["landuse"].map(lambda x: "F" if x == "F" else "notF")
df["lu_wvrest"] = df["landuse"].map(lambda x: "W" if x == "W" else "notW")

BASE = "soc ~ lat + long + elevation"

models = {
    "None":        smf.ols(BASE,                           data=df).fit(),
    "3-way":       smf.ols(BASE + " + C(lu_3way)",         data=df).fit(),
    "F vs rest":   smf.ols(BASE + " + C(lu_fvrest)",       data=df).fit(),
    "W vs rest":   smf.ols(BASE + " + C(lu_wvrest)",       data=df).fit(),
}

# ── Comparison table ───────────────────────────────────────────────────────────
print("=" * 62)
print("MODEL COMPARISON")
print("=" * 62)
print(f"{'Encoding':<14} {'n_dummies':>9} {'R²adj':>6} {'AIC':>8} {'BIC':>8}")
print("-" * 62)
n_dummies = {"None": 0, "3-way": 2, "F vs rest": 1, "W vs rest": 1}
for name, m in models.items():
    print(f"{name:<14} {n_dummies[name]:>9} {m.rsquared_adj:>6.3f} {m.aic:>8.1f} {m.bic:>8.1f}")

# ── F-tests: each binary vs 3-way (binary is nested — constrains one contrast) ─
print("\n" + "=" * 62)
print("F-TESTS: binary encoding vs 3-way")
print("(tests whether separating the third class is worth it)")
print("=" * 62)
m3 = models["3-way"]
for name in ("F vs rest", "W vs rest"):
    mb = models[name]
    ft = sm.stats.anova_lm(mb, m3)
    F, p = ft["F"].iloc[1], ft["Pr(>F)"].iloc[1]
    verdict = "3-way significantly better" if p < 0.05 else "binary is sufficient"
    print(f"  {name} vs 3-way:  F = {F:.3f}, p = {p:.4f}  →  {verdict}")

# ── F-tests: no land use vs each encoding ─────────────────────────────────────
print("\n" + "=" * 62)
print("F-TESTS: no land use vs each encoding")
print("=" * 62)
m0 = models["None"]
for name in ("3-way", "F vs rest", "W vs rest"):
    ft = sm.stats.anova_lm(m0, models[name])
    F, p = ft["F"].iloc[1], ft["Pr(>F)"].iloc[1]
    print(f"  None vs {name:<12}: F = {F:.3f}, p = {p:.4e}")

# ── Coefficients for each encoding ────────────────────────────────────────────
print("\n" + "=" * 62)
print("LAND USE COEFFICIENTS (relative to baseline)")
print("=" * 62)
coef_specs = {
    "3-way":     ("lu_3way",   "F"),
    "F vs rest": ("lu_fvrest", "F"),
    "W vs rest": ("lu_wvrest", "notW"),
}
for name, (col, baseline) in coef_specs.items():
    print(f"\n  {name}  (baseline = {baseline}):")
    params = models[name].params
    conf   = models[name].conf_int()
    pvals  = models[name].pvalues
    for term, val in params.items():
        if col in term:
            lo, hi = conf.loc[term]
            p = pvals[term]
            print(f"    {term:<35} coef = {val:+.2f}  95% CI [{lo:+.2f}, {hi:+.2f}]  p = {p:.4f}")

# ── Plot: coefficient comparison ───────────────────────────────────────────────
fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=False)
fig.suptitle("Land use coefficient estimates under each encoding\n(baseline = Forest or notW respectively)",
             fontsize=11, fontweight="bold")

plot_specs = [
    ("3-way",     "lu_3way",   "F"),
    ("F vs rest", "lu_fvrest", "F"),
    ("W vs rest", "lu_wvrest", "notW"),
]
for ax, (name, col, baseline) in zip(axes, plot_specs):
    m = models[name]
    params = m.params
    conf   = m.conf_int()
    terms  = [t for t in params.index if col in t]
    labels = [t.split("[T.")[-1].rstrip("]") for t in terms]
    coefs  = [params[t] for t in terms]
    lo     = [conf.loc[t, 0] for t in terms]
    hi     = [conf.loc[t, 1] for t in terms]
    errs   = [[c - l for c, l in zip(coefs, lo)],
              [h - c for c, h in zip(coefs, hi)]]
    x = np.arange(len(terms))
    ax.bar(x, coefs, color="steelblue", alpha=0.7, zorder=2)
    ax.errorbar(x, coefs, yerr=errs, fmt="none", color="black",
                capsize=5, linewidth=1.5, zorder=3)
    ax.axhline(0, color="crimson", linestyle="--", linewidth=1)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_title(f"{name}\nAIC = {m.aic:.1f}")
    ax.set_ylabel("Coefficient vs baseline")

plt.tight_layout()
plt.savefig(os.path.join(THIS_DIR, "..", "results", "eda_landuse_encoding.png"), dpi=150, bbox_inches="tight")
print("\nSaved: eda_landuse_encoding.png")
plt.show()
