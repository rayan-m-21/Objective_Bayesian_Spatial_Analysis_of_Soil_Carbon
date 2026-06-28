#!/usr/bin/env python3
import csv
import os
import glob
import rasterio
from rasterio.crs import CRS

THIS_DIR      = os.path.dirname(os.path.abspath(__file__))
ELEVATION_DIR = os.path.join(THIS_DIR, "..", "elevation_data")
INPUT_CSV     = os.path.join(THIS_DIR, "..", "data", "measured_soil_data.csv")
OUTPUT_CSV    = os.path.join(THIS_DIR, "..", "data", "measured_soil_data_filled.csv")

# Load all TIF files and their bounding boxes once
tif_files = glob.glob(os.path.join(ELEVATION_DIR, "*.tif"))

def get_elevation(lon, lat):
    """Sample elevation from the correct TIF file for a given lon/lat."""
    for tif_path in tif_files:
        with rasterio.open(tif_path) as src:
            bounds = src.bounds
            if bounds.left <= lon <= bounds.right and bounds.bottom <= lat <= bounds.top:
                row, col = src.index(lon, lat)
                # Check bounds
                if 0 <= row < src.height and 0 <= col < src.width:
                    value = src.read(1)[row, col]
                    nodata = src.nodata
                    if nodata is None or value != nodata:
                        return float(value)
    return None


# Read input
with open(INPUT_CSV, newline="") as f:
    reader = csv.DictReader(f)
    fieldnames = reader.fieldnames
    rows = list(reader)

# Track accuracy for already-filled values
errors = []
filled_count = 0
na_count = 0
not_found_count = 0

output_rows = []
for row in rows:
    lon = float(row["long"])
    lat = float(row["lat"])
    tif_elev = get_elevation(lon, lat)

    existing = row["elevation"].strip()
    is_na = existing.lower() in ("na", "nan", "", "null")

    if not is_na:
        # Compare old value to TIF before overwriting
        try:
            existing_val = float(existing)
            if tif_elev is not None:
                errors.append((existing_val, tif_elev, abs(existing_val - tif_elev)))
        except ValueError:
            pass

    # Overwrite all elevation values from TIF
    new_row = dict(row)
    if tif_elev is not None:
        new_row["elevation"] = str(round(tif_elev, 4))
        filled_count += 1
    else:
        not_found_count += 1
        new_row["elevation"] = "NA"
    if is_na:
        na_count += 1
    output_rows.append(new_row)

# Write output (strip any None keys from rows caused by trailing commas)
with open(OUTPUT_CSV, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(output_rows)

print(f"Output written to: {OUTPUT_CSV}")
print(f"\n--- NA Fill Summary ---")
print(f"  NA rows found:      {na_count}")
print(f"  Successfully filled: {filled_count}")
print(f"  Still NA (no TIF):  {not_found_count}")

if errors:
    abs_errors = [e[2] for e in errors]
    rel_errors = [abs(e[0] - e[1]) / abs(e[0]) * 100 for e in errors if e[0] != 0]
    mean_abs = sum(abs_errors) / len(abs_errors)
    max_abs  = max(abs_errors)
    min_abs  = min(abs_errors)
    mean_rel = sum(rel_errors) / len(rel_errors) if rel_errors else float("nan")

    exact_matches = sum(1 for e in errors if e[2] < 0.01)
    close_matches = sum(1 for e in errors if e[2] < 1.0)

    print(f"\n--- Accuracy of Pre-Filled Elevation Values (n={len(errors)}) ---")
    print(f"  Mean absolute error:   {mean_abs:.4f} m")
    print(f"  Max absolute error:    {max_abs:.4f} m")
    print(f"  Min absolute error:    {min_abs:.4f} m")
    print(f"  Mean relative error:   {mean_rel:.4f} %")
    print(f"  Exact matches (<0.01m): {exact_matches} ({100*exact_matches/len(errors):.1f}%)")
    print(f"  Close matches (<1.0m):  {close_matches} ({100*close_matches/len(errors):.1f}%)")

    # Show worst offenders
    errors.sort(key=lambda x: x[2], reverse=True)
    print(f"\n  Top 5 largest discrepancies:")
    print(f"  {'Existing':>12}  {'TIF':>12}  {'|Diff|':>10}")
    for orig, tif, diff in errors[:5]:
        print(f"  {orig:>12.4f}  {tif:>12.4f}  {diff:>10.4f}")
else:
    print("\nNo pre-filled elevation values to compare.")
