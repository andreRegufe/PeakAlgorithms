r"""
PeakCompare - untargeted comparison of metabolomic profiles (MZmine 4 + Python)
================================================================================

Pipeline:
  1. Builds an MZmine batch file for your .mzML files (from mzmine_batch_template.mzbatch)
  2. Runs MZmine in headless mode (no window) -> feature matrix (.csv)
  3. Merges split peaks, removes blank / low-intensity signals
  4. Compares each TREATMENT group against each REFERENCE group
  5. Exports an Excel table and relative-abundance plots (PNG + SVG)

Works with any design with at least two conditions, for example:
  - control vs treated                      (1 reference, 1 treatment)
  - 2 monocultures vs 1 or more co-cultures (2 references, n treatments)

How to run (from any folder):
    python PeakCompare/PeakCompare.py

Before running, edit ONLY the "USER SETTINGS" section below:
    - SAMPLES                         : your .mzML file names and the group of each one
    - BLANK / REFERENCES / TREATMENTS : the role of each group
    - MZMINE_PATH                     : only if MZmine is not found automatically

By default, the .mzML files are read from the folder  PeakCompare/input/mzML/
and all results are saved in  PeakCompare/output/
"""

import os
import re
import sys
import shutil
import platform
import subprocess
from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

import pandas as pd
import matplotlib
matplotlib.use("Agg")  # no display needed (works on servers, WSL and headless machines)
import matplotlib.pyplot as plt
import seaborn as sns

# Folder that contains this script (do not edit)
BASE_DIR = Path(__file__).resolve().parent

# =============================================================================
# 1. USER SETTINGS  (EDIT HERE)
# =============================================================================

# --- Samples ---------------------------------------------------------------------
# One line per .mzML file:   "file name.mzML": "group name"
# Group names are free text (no spaces recommended).
# Files with the same group name are treated as replicates (their mean is used).
SAMPLES = {
    "BlankA.mzML":  "Blank",
    "SampleA.mzML": "Control",
    "SampleB.mzML": "Treatment",
}

# --- Group roles -------------------------------------------------------------------
# Use the group names written in SAMPLES.
BLANK = "Blank"              # None if there is no blank sample
REFERENCES = ["Control"]     # baseline / control group(s): 1 or more
TREATMENTS = ["Treatment"]   # each one is compared with each reference

# Optional extra comparisons between any two groups: (treatment, baseline)
# Leave as [] if not needed.
EXTRA_COMPARISONS = []

# -----------------------------------------------------------------------------
# EXAMPLE - configuration used in the thesis (co-culture assay)
# Two cyanobacterial strains (monocultures) and their co-cultures at three
# inoculum ratios. Copy this block over the settings above and adapt it:
#
# SAMPLES = {
#     "Blank_03.mzML":   "Blank",
#     "AFR_III_03.mzML": "VNC002B1",     # monoculture A
#     "AFR_III_06.mzML": "VNC002C1",     # monoculture B
#     "AFR_III_09.mzML": "CoCult_1_1",   # co-culture, ratio 1:1
#     "AFR_III_12.mzML": "CoCult_1_2",   # co-culture, ratio 1:2
#     "AFR_III_15.mzML": "CoCult_2_1",   # co-culture, ratio 2:1
# }
# BLANK = "Blank"
# REFERENCES = ["VNC002B1", "VNC002C1"]
# TREATMENTS = ["CoCult_1_1", "CoCult_1_2", "CoCult_2_1"]
# EXTRA_COMPARISONS = [("CoCult_2_1", "CoCult_1_1")]
#
# -> each co-culture is compared with each monoculture, plus 2:1 vs 1:1.
# -----------------------------------------------------------------------------

# --- Output --------------------------------------------------------------------
# Each run gets its own subfolder inside OUTPUT_DIR, named after RUN_NAME:
#   output/Run01/  -> all results of RUN_NAME = "Run01"
#   output/Run02/  -> all results of RUN_NAME = "Run02"
# Use a new RUN_NAME for each analysis to keep previous results.
RUN_NAME = "Run01"                   # name of this run (folder, file names and plot titles)
OUTPUT_DIR = BASE_DIR / "output"     # EDIT HERE to save results elsewhere

# MZmine is skipped if the feature matrix of this RUN_NAME already exists and
# contains all the samples above (saves time). Set True to always run MZmine again.
FORCE_MZMINE = False

# --- Input folder ------------------------------------------------------------------
# Folder with the .mzML files (EDIT HERE if your files are elsewhere, e.g.
# Path("/Users/your_name/data/mzML") or Path(r"C:\Users\your_name\data\mzML")).
MZML_FOLDER = BASE_DIR / "input" / "mzML"

# --- MZmine executable -------------------------------------------------------
# Leave "" to detect MZmine automatically in the default install locations.
# If it is not found, write the full path to the executable, for example:
#   macOS        : "/Applications/mzmine.app/Contents/MacOS/mzmine"
#   Windows      : r"C:\Program Files\mzmine\mzmine.exe"
#   Linux        : "/opt/mzmine/bin/mzmine"
#   WSL (Ubuntu) : "/mnt/c/Program Files/mzmine/mzmine.exe"
# You can also set the environment variable MZMINE_PATH instead of editing this line.
MZMINE_PATH = ""

# MZmine processing template (normally no need to change)
BATCH_TEMPLATE = BASE_DIR / "mzmine_batch_template.mzbatch"

# --- Analysis parameters -----------------------------------------------------------
MIN_RT_MINUTES = 0.5        # features eluting before this RT (min) are removed
MIN_INTENSITY = 100_000     # keep a feature if at least one group reaches this area
MERGE_MZ_TOL = 0.015        # m/z tolerance (Da) to merge split peaks
MERGE_RT_TOL = 2.5          # RT tolerance (min) to merge split peaks

# Group used to sort features before merging split peaks and to sort the final table.
# None = last group in TREATMENTS.
SORT_REFERENCE = None

# =============================================================================
# 2. DERIVED SETTINGS  (do not edit)
# =============================================================================

RUN_TAG = re.sub(r'[\\/:*?"<>|\s]+', "_", RUN_NAME.strip())   # RUN_NAME safe for file names
RUN_DIR = OUTPUT_DIR / RUN_TAG                                     # output/<RUN_NAME>/
CSV_MZMINE = RUN_DIR / f"{RUN_TAG}_mzmine_feature_matrix.csv"
BATCH_RUN = RUN_DIR / f"{RUN_TAG}_mzmine_batch.mzbatch"
OUTPUT_EXCEL = RUN_DIR / f"{RUN_TAG}_PeakCompare_results.xlsx"
MZML_FILES = [MZML_FOLDER / name for name in SAMPLES]
GROUPS = list(dict.fromkeys(SAMPLES.values()))          # unique groups, in order
SORT_GROUP = SORT_REFERENCE or (TREATMENTS[-1] if TREATMENTS else None)
PLOT_COLORS = ["#5a7bb5", "#de8b5d", "#6aa66a", "#b5655a", "#8a6bb5", "#b5a35a"]


def col(group):
    """Intensity column name of a group."""
    return f"Int_{group}"


def area_col(file_name):
    """Name of the area column of a file in the MZmine CSV."""
    return f"datafile:{file_name}:area"


# =============================================================================
# 3. HELPERS: MZmine location and cross-platform paths
# =============================================================================

def is_wsl():
    """True when running inside WSL (Ubuntu on Windows)."""
    return "microsoft" in platform.uname().release.lower()


def find_mzmine():
    """Returns the MZmine executable, or stops with instructions if not found."""
    candidates = []
    if MZMINE_PATH:
        candidates.append(MZMINE_PATH)
    if os.environ.get("MZMINE_PATH"):
        candidates.append(os.environ["MZMINE_PATH"])

    system = platform.system()
    if system == "Darwin":
        candidates += ["/Applications/mzmine.app/Contents/MacOS/mzmine",
                       "/Applications/MZmine.app/Contents/MacOS/MZmine"]
    elif system == "Windows":
        candidates += [r"C:\Program Files\mzmine\mzmine.exe",
                       os.path.expandvars(r"%LOCALAPPDATA%\Programs\mzmine\mzmine.exe")]
    else:  # Linux / WSL
        candidates += [shutil.which("mzmine") or "", "/opt/mzmine/bin/mzmine", "/usr/bin/mzmine"]
        if is_wsl():
            candidates += ["/mnt/c/Program Files/mzmine/mzmine.exe"]

    for c in candidates:
        if c and os.path.isfile(c):
            return c

    print("[!] MZmine was not found.")
    print("    Write the full path to the MZmine executable in MZMINE_PATH")
    print("    (section 'USER SETTINGS' at the top of PeakCompare.py).")
    sys.exit(1)


def to_mzmine_path(path, mzmine_exec):
    """
    Converts a path to the format MZmine understands.
    Only needed when running in WSL with the Windows version of MZmine (.exe).
    """
    path = str(Path(path).resolve())
    if is_wsl() and mzmine_exec.lower().endswith(".exe"):
        return subprocess.check_output(["wslpath", "-w", path], text=True).strip()
    return path


def relative_to_batch(path):
    """Path of a file relative to the folder of the batch file (MZmine also stores this)."""
    try:
        return os.path.relpath(Path(path).resolve(), BATCH_RUN.parent.resolve())
    except ValueError:  # different drives on Windows
        return str(Path(path).resolve())


# =============================================================================
# 4. PROCESSING FUNCTIONS
# =============================================================================

def check_settings():
    """Stops with a clear message if the settings are not consistent."""
    errors = []
    if not REFERENCES:
        errors.append("REFERENCES is empty: write at least one reference/control group.")
    if not TREATMENTS:
        errors.append("TREATMENTS is empty: write at least one group to compare.")
    used = [BLANK, SORT_REFERENCE, *REFERENCES, *TREATMENTS,
            *[g for pair in EXTRA_COMPARISONS for g in pair]]
    for g in used:
        if g is not None and g not in GROUPS:
            errors.append(f"Group '{g}' is used in the settings but does not exist in SAMPLES "
                          f"(groups in SAMPLES: {', '.join(GROUPS)}).")
    overlap = set(REFERENCES) & set(TREATMENTS)
    if overlap:
        errors.append(f"Group(s) {', '.join(overlap)} cannot be both REFERENCE and TREATMENT.")
    if not BATCH_TEMPLATE.exists():
        errors.append(f"MZmine template not found: {BATCH_TEMPLATE}")
    if errors:
        print("[!] Please fix the USER SETTINGS at the top of PeakCompare.py:")
        for e in errors:
            print(f"    - {e}")
        sys.exit(1)


def check_input_files():
    """Stops and suggests a SAMPLES block if the .mzML files do not match SAMPLES."""
    if not MZML_FOLDER.is_dir():
        MZML_FOLDER.mkdir(parents=True, exist_ok=True)
        print(f"[*] Created the input folder: {MZML_FOLDER}")
    missing = [f.name for f in MZML_FILES if not f.exists()]
    if not missing:
        return
    print("[!] These files are listed in SAMPLES but were not found in the input folder:")
    for m in missing:
        print(f"    - {m}")
    found = sorted(f.name for f in MZML_FOLDER.glob("*") if f.suffix.lower() == ".mzml")
    print(f"\n    Input folder: {MZML_FOLDER}")
    if found:
        print("    .mzML files found there:")
        for f in found:
            print(f"    - {f}")
        print("\n    Edit SAMPLES (USER SETTINGS, top of PeakCompare.py) to match your files.")
        print("    Copy this block and replace each \"GROUP\" with the group of the file:\n")
        print("SAMPLES = {")
        for f in found:
            print(f'    "{f}": "GROUP",')
        print("}")
        print("\n    Then set BLANK, REFERENCES and TREATMENTS using those group names.")
    else:
        print("    No .mzML files were found there. Copy your files to this folder.")
    sys.exit(1)


def matrix_is_up_to_date():
    """True if the MZmine matrix of this RUN_NAME exists and contains every file in SAMPLES."""
    if not CSV_MZMINE.exists():
        return False
    columns = pd.read_csv(CSV_MZMINE, nrows=0).columns
    return all(area_col(name) in columns for name in SAMPLES)


def run_mzmine_headless_dynamic():
    """Writes a batch file for the current samples and runs MZmine without a window."""
    check_input_files()
    mzmine_exec = find_mzmine()
    print(f"[*] MZmine found: {mzmine_exec}")
    print("[*] Updating the MZmine batch template for the current samples...")
    RUN_DIR.mkdir(parents=True, exist_ok=True)

    xml_content = BATCH_TEMPLATE.read_text(encoding="utf-8")

    # Insert the .mzML files
    files_block = "\n".join(
        f"            <file relative_path={quoteattr(relative_to_batch(f))}>"
        f"{escape(to_mzmine_path(f, mzmine_exec))}</file>"
        for f in MZML_FILES
    )
    xml_content = re.sub(
        r'(<parameter name="File names">)(.*?)(</parameter>)',
        lambda m: m.group(1) + "\n" + files_block + "\n        " + m.group(3),
        xml_content, count=1, flags=re.DOTALL,
    )

    # Insert the output CSV (and remove the list of previously used files)
    csv_tag = (f"<current_file relative_path={quoteattr(relative_to_batch(CSV_MZMINE))}>"
               f"{escape(to_mzmine_path(CSV_MZMINE, mzmine_exec))}</current_file>")
    xml_content = re.sub(r"<current_file[^>]*>.*?</current_file>|<current_file\s*/>",
                         lambda m: csv_tag, xml_content, count=1, flags=re.DOTALL)
    xml_content = re.sub(r"\s*<last_file>.*?</last_file>", "", xml_content, flags=re.DOTALL)

    BATCH_RUN.write_text(xml_content, encoding="utf-8")
    print(f"[*] Batch file written: {BATCH_RUN}")

    print("[*] Running MZmine in headless mode (this can take several minutes)...")
    try:
        subprocess.run([mzmine_exec, "-batch", to_mzmine_path(BATCH_RUN, mzmine_exec)], check=True)
    except subprocess.CalledProcessError as e:
        print(f"[!] MZmine stopped with an error (exit code {e.returncode}). See the MZmine output above.")
        print("    Tip: open MZmine once with its normal window and log in, then run this script again.")
        sys.exit(1)
    print("[*] MZmine finished successfully!")


def load_matrix(csv_path):
    """
    Loads the MZmine feature matrix and returns m/z, RT and one intensity column
    per group (mean of the replicates when a group has more than one file).
    """
    print(f"[*] Loading feature matrix: {csv_path}")
    df_raw = pd.read_csv(csv_path)

    missing = [area_col(n) for n in SAMPLES if area_col(n) not in df_raw.columns]
    if missing:
        print("[!] These columns are not in the MZmine matrix:")
        for m in missing:
            print(f"    - {m}")
        print("    Check that the file names in SAMPLES match the .mzML files exactly,")
        print("    or set FORCE_MZMINE = True to run MZmine again.")
        sys.exit(1)

    df = pd.DataFrame({"m/z": df_raw["mz"], "RT": df_raw["rt"]})
    for group in GROUPS:
        files = [area_col(n) for n, g in SAMPLES.items() if g == group]
        df[col(group)] = df_raw[files].fillna(0).mean(axis=1)
    return df


def condense_peaks(df, mz_tol=MERGE_MZ_TOL, rt_tol=MERGE_RT_TOL):
    """Merges features split by detector saturation (peak splitting) into one feature."""
    print("[*] Merging split peaks (peak splitting)...")
    df = df.sort_values(by=col(SORT_GROUP), ascending=False).reset_index(drop=True)
    merged_rows = []
    visited = set()
    samples = [c for c in df.columns if c.startswith("Int_")]

    for i in range(len(df)):
        if i in visited:
            continue
        t_mz, t_rt = df.loc[i, "m/z"], df.loc[i, "RT"]

        mask = (~df.index.isin(visited)) & \
               (abs(df["m/z"] - t_mz) <= mz_tol) & \
               (abs(df["RT"] - t_rt) <= rt_tol)
        matches = df[mask]
        visited.update(matches.index)

        merged_row = matches.iloc[0].copy()
        merged_row["m/z"] = matches["m/z"].mean()
        merged_row["RT"] = matches["RT"].mean()
        for s in samples:
            merged_row[s] = matches[s].sum()
        merged_rows.append(merged_row)

    return pd.DataFrame(merged_rows)


def calc_fc(trt, bsl, target_name):
    """Percentage change of a treatment relative to a baseline."""
    if trt > 0 and bsl == 0:
        return f"Exclusive to {target_name}"
    if trt == 0 and bsl > 0:
        return "-100.00%"
    if trt == 0 and bsl == 0:
        return "0.00%"
    return f"{((trt - bsl) / bsl) * 100:.2f}%"


def analyze_ratios(df):
    """Applies the blank and intensity filters and computes the comparisons."""
    print("[*] Applying filters and computing differential expression...")
    df = df[df["RT"] >= MIN_RT_MINUTES].copy()

    biological = [col(g) for g in GROUPS if g != BLANK]

    # 1. Blank filter: signals not above the blank are set to zero
    if BLANK is not None:
        for c in biological:
            df.loc[df[c] <= df[col(BLANK)], c] = 0

    # 2. Intensity threshold: keep features above MIN_INTENSITY in at least one group
    df = df[(df[biological] >= MIN_INTENSITY).any(axis=1)].copy()

    # 3. Each treatment vs each reference
    for ref in REFERENCES:
        for trt in TREATMENTS:
            df[f"FC ({trt} vs {ref})"] = df.apply(
                lambda r: calc_fc(r[col(trt)], r[col(ref)], trt), axis=1)

    # 4. Extra comparisons
    for trt, bsl in EXTRA_COMPARISONS:
        df[f"Abs_Diff ({trt} vs {bsl})"] = df[col(trt)] - df[col(bsl)]
        df[f"FC ({trt} vs {bsl})"] = df.apply(
            lambda r: calc_fc(r[col(trt)], r[col(bsl)], trt), axis=1)

    return df.sort_values(by=col(SORT_GROUP), ascending=False)


def generate_plots(df):
    """For each treatment, plots the change in relative abundance vs each reference."""
    print("[*] Generating plots...")
    sns.set_theme(style="whitegrid", font_scale=1.05)

    def rel(group):
        total = df[col(group)].sum()
        return df[col(group)] / total * 100 if total > 0 else df[col(group)] * 0

    df_sorted = df.sort_values(by="RT")
    for trt in TREATMENTS:
        n = len(REFERENCES)
        fig, axes = plt.subplots(n, 1, figsize=(16, 5 * n), sharex=True, squeeze=False)
        fig.suptitle(f"PeakCompare: {trt} Impact (Relative Abundance) - {RUN_NAME}",
                     fontsize=18, fontweight="bold")

        for i, (ax, ref) in enumerate(zip(axes[:, 0], REFERENCES)):
            shift = (rel(trt) - rel(ref)).loc[df_sorted.index]
            ax.vlines(df_sorted["RT"], ymin=0, ymax=shift, color=PLOT_COLORS[i % len(PLOT_COLORS)],
                      linewidth=1.5, label=f"Shift ({trt} vs {ref})")
            ax.axhline(0, color="black", linewidth=1.5)
            ax.set_title(f"{trt} vs {ref}", fontweight="bold", fontsize=12)
            ax.set_ylabel("Rel. Abundance Difference (%)", fontsize=10)
            ax.legend(loc="upper right")
            ax.grid(True, linestyle="--", alpha=0.4)
        axes[-1, 0].set_xlabel("Retention Time (min)", fontsize=12)

        fig.tight_layout(rect=(0, 0, 1, 0.95))

        png_name = RUN_DIR / f"{RUN_TAG}_Plot_{trt}.png"
        svg_name = RUN_DIR / f"{RUN_TAG}_Plot_{trt}.svg"
        fig.savefig(png_name, dpi=300, bbox_inches="tight")
        fig.savefig(svg_name, format="svg", bbox_inches="tight")
        plt.close(fig)
        print(f"[*] Plots saved: {png_name.name} and {svg_name.name}")


# =============================================================================
# 5. MAIN PIPELINE
# =============================================================================

def main():
    print("=== PeakCompare ===")
    check_settings()
    RUN_DIR.mkdir(parents=True, exist_ok=True)
    print(f"[*] Run '{RUN_NAME}': results will be saved in {RUN_DIR}")

    # Skip MZmine if the matrix of this run already exists with all the samples
    if not FORCE_MZMINE and matrix_is_up_to_date():
        print(f"[*] '{CSV_MZMINE.name}' already exists with all samples: skipping MZmine.")
        print("    (Set FORCE_MZMINE = True to run MZmine again.)")
    else:
        if CSV_MZMINE.exists() and not FORCE_MZMINE:
            print(f"[*] '{CSV_MZMINE.name}' does not match the current SAMPLES: running MZmine again.")
        run_mzmine_headless_dynamic()
        if not CSV_MZMINE.exists():
            print(f"[!] MZmine did not create the expected file: {CSV_MZMINE}")
            sys.exit(1)

    df_aligned = load_matrix(CSV_MZMINE)
    df_condensed = condense_peaks(df_aligned)
    df_final = analyze_ratios(df_condensed)

    df_final.to_excel(OUTPUT_EXCEL, index=False)
    generate_plots(df_final)

    print("\n[*] Pipeline finished successfully!")
    print(f"[*] {len(df_final)} features kept after filtering.")
    print(f"[*] Results saved in: {RUN_DIR}")


if __name__ == "__main__":
    main()
