"""
======================================================================
 CT Core/Box Batch Processor (Nested Directory Version)
======================================================================
 This script walks through your "Dual Energy" directory structure:

   T:\2509-04_Wexpro_CB241\Dual Energy\
       ├── Core 01\
       │   ├── B-001\
       │   │   ├── 2509-04C01B001H\
       │   │   └── 2509-04C01B001L\
       │   ├── B-002\
       │   │   ├── 2509-04C01B002H\
       │   │   └── 2509-04C01B002L\
       │   └── ...
       └── Core 02\B-001\2509-04C02B001H\...

 It processes only the folders ending in "H".

 For each folder:
   - Extracts core and box numbers from the folder name
   - Finds the matching top depth from the inventory file
   - Runs ImageJ (non-headless) with process_core_box.ijm
   - Collects each folder’s CSV output
   - Appends results into one combined CSV in a Results folder
======================================================================
"""

import os
import re
import subprocess
import pandas as pd

# ---------------------------- USER SETTINGS ----------------------------

# Path to ImageJ executable (classic or Fiji)
imagej_exe = r"C:\Users\evan.kias\OneDrive - W.D. VON GONTEN & CO\Desktop\ImageJ\ImageJ.exe"

# Path to your ImageJ macro
macro_path = r"C:\Users\evan.kias\OneDrive - W.D. VON GONTEN & CO\Documents\Scripts\Python\Erosion_Index_Calculator\src\process_core_box.ijm"
# If there are other files in the folder, you need to run this macro instead:
# macro_path = r"C:\Users\evan.kias\OneDrive - W.D. VON GONTEN & CO\Documents\Scripts\Python\Erosion_Index_Calculator\src\process_core_box_dcms.ijm"

# Base directory where all "Core ##" folders live
base_dir = r"T:\2509-04_Wexpro_CB241\Dual Energy"

# Path to the depth inventory CSV
depth_list_path = r"C:\Users\evan.kias\OneDrive - W.D. VON GONTEN & CO\Documents\Scripts\Python\Erosion_Index_Calculator\data_raw\ChurchButtes_Inventory_EK_V1.csv"

# Output directory for combined CSV
results_dir = os.path.join(os.path.dirname(base_dir), "Results")
os.makedirs(results_dir, exist_ok=True)
combined_csv = os.path.join(results_dir, "combined_circle_area_results.csv")

# -----------------------------------------------------------------------


# === Load depth inventory ===
depth_df = pd.read_csv(depth_list_path)
depth_df.columns = [c.strip() for c in depth_df.columns]


# === Helper: get depth for folder name ===
def get_depth(folder_name: str, depth_df: pd.DataFrame):
    """
    Extract core and box numbers from folder names like '2509-04C02B005H'
    and return the matching top depth (float) from the inventory DataFrame.
    """
    match = re.search(r"C(\d+)[A-Z]?B(\d+)", folder_name, re.IGNORECASE)
    if not match:
        print(f"⚠️  No core/box match found in folder name: {folder_name}")
        return None

    core_num = match.group(1).lstrip("0")   # '02' -> '2'
    box_num = match.group(2).lstrip("0")    # '005' -> '5'

    df = depth_df.copy()
    df.columns = [c.strip().lower() for c in df.columns]
    df["core"] = df["core"].astype(str).str.strip()
    df["box"] = df["box"].astype(str).str.strip()

    match_row = df[
        (df["core"] == core_num) &
        (df["box"] == box_num)
    ]

    if match_row.empty:
        print(f"⚠️  No match found in inventory for Core {core_num}, Box {box_num} ({folder_name})")
        return None

    depth_val = match_row.iloc[0][df.columns[2]]
    try:
        return float(depth_val)
    except Exception:
        print(f"⚠️  Invalid depth value for {folder_name}: {depth_val}")
        return None


# === Helper: run ImageJ macro (non-headless) ===
def run_imagej_macro(imagej_exe, macro_path, folder_path, top_depth):
    """
    Launch ImageJ GUI and run the macro for the specified folder.
    The macro must end with run("Quit"); to allow Python to continue.
    """
    arg_str = f"{folder_path},{top_depth}"
    cmd = f'"{imagej_exe}" -macro "{macro_path}" "{arg_str}"'

    print("\n-----------------------------------------------------")
    print("Running ImageJ command:\n", cmd)
    print("-----------------------------------------------------\n")

    proc = subprocess.Popen(cmd, shell=True)
    try:
        proc.wait(timeout=900)  # wait up to 15 minutes
    except subprocess.TimeoutExpired:
        print("⚠️  ImageJ did not close after 15 minutes — forcing quit.")
        proc.terminate()


# -----------------------------------------------------------------------
#                       MAIN RECURSIVE LOOP
# -----------------------------------------------------------------------

results = []

print(f"\n🔍 Scanning base directory:\n{base_dir}\n")

for root, dirs, files in os.walk(base_dir):
    for d in dirs:
        # Only process folders that end in "H" (skip "L")
        if not d.endswith("H"):
            continue

        folder_path = os.path.join(root, d)
        folder_name = os.path.basename(folder_path)

        # Skip anything that doesn’t follow expected naming convention
        if not re.search(r"C\d+B\d+", folder_name):
            continue

        # Get matching top depth
        top_depth = get_depth(folder_name, depth_df)
        if top_depth is None:
            continue

        print(f"▶ Processing: {folder_name}")
        print(f"   Path: {folder_path}")
        print(f"   Top Depth: {top_depth} ft")

        # Run ImageJ macro for this folder
        run_imagej_macro(imagej_exe, macro_path, folder_path, top_depth)

        # Look for result file
        result_csv = os.path.join(folder_path, "circle_area_results_inch_erosion.csv")
        if os.path.exists(result_csv):
            df = pd.read_csv(result_csv)
            df.insert(0, "Folder", folder_name)
            df.insert(1, "Core", re.search(r"C(\d+)", folder_name).group(1))
            df.insert(2, "Box", re.search(r"B(\d+)", folder_name).group(1))
            df.insert(3, "TopDepth_ft", top_depth)
            results.append(df)
        else:
            print(f"⚠️  No result CSV found in {folder_path}")

# -----------------------------------------------------------------------
#                        COMBINE RESULTS
# -----------------------------------------------------------------------
if results:
    combined = pd.concat(results, ignore_index=True)
    combined.to_csv(combined_csv, index=False)
    print(f"\n✅ Combined results saved to:\n{combined_csv}\n")
else:
    print("\n⚠️  No CSV files were found or processed.\n")
