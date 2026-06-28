import glob
import os

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import rasterio
from rasterio.merge import merge
import pandas as pd

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
ELEVATION_DIR = os.path.join(THIS_DIR, "..", "elevation_data")
CSV_PATH = os.path.join(THIS_DIR, "..", "data", "measured_soil_data_filled.csv")
OUT_PATH = os.path.join(THIS_DIR, "..", "results", "elevation_map_landuse.png")
DOWNSAMPLE = 8

# ── Load and mosaic all TIF tiles ─────────────────────────────────────────────
tif_files = sorted(glob.glob(os.path.join(ELEVATION_DIR, "USGS_1_*.tif")))
print(f"Mosaicking {len(tif_files)} tiles...")

datasets = [rasterio.open(f) for f in tif_files]
mosaic, mosaic_transform = merge(datasets, res=(datasets[0].res[0] * DOWNSAMPLE,
                                                datasets[0].res[1] * DOWNSAMPLE))
for ds in datasets:
    ds.close()

elev_raster = mosaic[0].astype(float)
nodata_val = datasets[0].nodata
elev_raster[elev_raster == nodata_val] = np.nan

left   = mosaic_transform.c
top    = mosaic_transform.f
right  = left + mosaic_transform.a * elev_raster.shape[1]
bottom = top  + mosaic_transform.e * elev_raster.shape[0]
extent = [left, right, bottom, top]

# ── Load sample points ─────────────────────────────────────────────────────────
df = pd.read_csv(CSV_PATH)

# ── Land use style map ─────────────────────────────────────────────────────────
land_use_styles = {
    "F": {"marker": "o", "label": "Forest (F)"},
    "W": {"marker": "s", "label": "Wetland (W)"},
    "P": {"marker": "^", "label": "Pasture (P)"},
    "X": {"marker": "D", "label": "Unknown (X)"},
}

# ── Plot ───────────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(16, 7),
                         gridspec_kw={"width_ratios": [2, 1]})
fig.suptitle("Virginia Soil Carbon — Elevation", fontsize=14, fontweight="bold")

# Left panel: spatial map
ax = axes[0]

vmin, vmax = np.nanpercentile(elev_raster, [2, 98])
im = ax.imshow(elev_raster, extent=extent, origin="upper",
               cmap="terrain", vmin=vmin, vmax=vmax, aspect="equal")
cbar_raster = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
cbar_raster.set_label("Raster elevation (m)", fontsize=9)

# Scatter each land use group with its own marker; colour by sample elevation
norm = plt.Normalize(df["elevation"].min(), df["elevation"].max())
cmap = plt.cm.plasma

for lu, style in land_use_styles.items():
    group = df[df["landuse"] == lu]
    if group.empty:
        continue
    sc = ax.scatter(group["long"], group["lat"],
                    c=group["elevation"], cmap=cmap, norm=norm,
                    marker=style["marker"], s=35,
                    edgecolors="white", linewidths=0.4, zorder=3,
                    label=style["label"])

# Single colorbar for sample elevation (re-use last mappable)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
cbar_pts = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.05)
cbar_pts.set_label("Sample elevation (m)", fontsize=9)

ax.set_xlabel("Longitude")
ax.set_ylabel("Latitude")
ax.set_title("Elevation raster + sample sites (shape = land use)")
ax.xaxis.set_major_formatter(mticker.FormatStrFormatter("%.1f°"))
ax.yaxis.set_major_formatter(mticker.FormatStrFormatter("%.1f°"))
ax.legend(loc="upper left", fontsize=8)

# Right panel: elevation histogram
ax2 = axes[1]
elev_vals = df["elevation"].dropna()
ax2.hist(elev_vals, bins=40, color="steelblue", edgecolor="white", linewidth=0.5)
ax2.axvline(elev_vals.mean(), color="crimson", linestyle="--", linewidth=1.2,
            label=f"Mean {elev_vals.mean():.0f} m")
ax2.axvline(elev_vals.median(), color="orange", linestyle="--", linewidth=1.2,
            label=f"Median {elev_vals.median():.0f} m")
ax2.set_xlabel("Elevation (m)")
ax2.set_ylabel("Count")
ax2.set_title("Distribution of sample elevations")
ax2.legend(fontsize=9)

plt.tight_layout()
plt.savefig(OUT_PATH, dpi=150, bbox_inches="tight")
print(f"Saved: {OUT_PATH}")
plt.show()
