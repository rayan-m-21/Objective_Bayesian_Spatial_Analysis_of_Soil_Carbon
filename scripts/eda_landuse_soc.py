import os
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
df = pd.read_csv(os.path.join(THIS_DIR, "..", "data", "measured_soil_data_filled.csv"))

land_use_labels = {"F": "Forest", "W": "Wetland", "P": "Pasture", "X": "Unknown"}
land_use_types = sorted(df["landuse"].dropna().unique())

fig, axes = plt.subplots(1, len(land_use_types), figsize=(4 * len(land_use_types), 5), sharey=False)

for ax, lu in zip(axes, land_use_types):
    subset = df[df["landuse"] == lu]["soc"].dropna()
    ax.hist(subset, bins=30, edgecolor="white", linewidth=0.4, color="steelblue")
    label = land_use_labels.get(lu, lu)
    ax.set_title(f"{label} ({lu})\nn = {len(subset)}", fontsize=11)
    ax.set_xlabel("SOC")
    ax.set_ylabel("Count")
    ax.axvline(subset.median(), color="firebrick", linestyle="--", linewidth=1.2, label=f"Median: {subset.median():.1f}")
    ax.axvline(subset.mean(), color="darkorange", linestyle=":", linewidth=1.2, label=f"Mean: {subset.mean():.1f}")
    ax.legend(fontsize=8)

fig.suptitle("SOC distribution by land use", fontsize=13, fontweight="bold", y=1.02)
plt.tight_layout()
plt.savefig(os.path.join(THIS_DIR, "..", "results", "eda_landuse_soc.png"), dpi=150, bbox_inches="tight")
plt.show()
print("Saved to eda_landuse_soc.png")

print("\nSummary statistics by land use:")
print(df.groupby("landuse")["soc"].describe().round(2))
