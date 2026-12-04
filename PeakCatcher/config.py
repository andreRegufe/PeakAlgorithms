r"""
PeakCatcher configuration
=========================

This is the ONLY file you need to edit to run PeakCatcher.

By default, every path is relative to the PeakCatcher folder, so the tool works
on any computer without changes, as long as you keep this folder structure:

    PeakCatcher/
    ├── PeakCatcher.py         <- run this file
    ├── config.py              <- this file (inputs, outputs and parameters)
    ├── input/
    │   ├── targets_table.xlsx <- list of compounds to search for
    │   └── mzML/              <- put your .mzML files here
    ├── output/                <- results (created automatically)
    │   ├── Run01/             <- one folder per RUN_NAME
    │   │   ├── Run01_PeakCatcher_results.xlsx
    │   │   └── spectra_plots/ <- one SVG spectrum per detected target
    │   └── Run02/ ...
    ├── databases/             <- adducts and isotopes tables (do not move)
    └── utilities/             <- internal code (no need to edit)

If your files are somewhere else, replace the paths below with the full path
to your files, for example:
    macOS / Linux : Path("/Users/your_name/data/mzML")
    Windows       : Path(r"C:\Users\your_name\data\mzML")
    WSL (Ubuntu)  : Path("/mnt/c/Users/your_name/data/mzML")
"""

import re
from pathlib import Path

# Folder that contains this file (do not edit)
BASE_DIR = Path(__file__).resolve().parent

# =============================================================================
# 1. INPUT FILES  (EDIT HERE if your files are in another location)
# =============================================================================

# Excel table with the targets to search for.
# Required columns: Target | Sample | mz | rt   (optional column: Info)
#   - Sample : name of the .mzML file WITHOUT the extension (e.g. I_016)
#   - mz     : target m/z of the [M+H]+ ion
#   - rt     : expected retention time, in minutes
TARGET_TABLE = BASE_DIR / "input" / "targets_table.xlsx"

# Folder that contains the .mzML files listed in the "Sample" column
FOLDER_MZML = BASE_DIR / "input" / "mzML"

# Reference tables (shipped with the repository, normally no need to change)
ADDUCTS_TABLE = BASE_DIR / "databases" / "adducts_table.xlsx"
ISOTOPES_TABLE = BASE_DIR / "databases" / "isotopes_table.xlsx"

# =============================================================================
# 2. OUTPUT  (EDIT HERE to change where / how results are saved)
# =============================================================================

# Each run gets its own subfolder inside OUTPUT_DIR, named after RUN_NAME:
#   output/Run01/  -> all results of RUN_NAME = "Run01"
#   output/Run02/  -> all results of RUN_NAME = "Run02"
# Use a new RUN_NAME for each analysis to keep previous results.
RUN_NAME = "Run01"                             # name of this run (folder and file names)

OUTPUT_DIR = BASE_DIR / "output"               # folder that holds all run folders
OUTPUT_EXCEL_NAME = "PeakCatcher_results.xlsx" # results table (prefixed with RUN_NAME)
PLOTS_FOLDER_NAME = "spectra_plots"            # subfolder of the run folder for the spectra

# Derived paths (do not edit)
RUN_TAG = re.sub(r'[\\/:*?"<>|\s]+', "_", RUN_NAME.strip())   # RUN_NAME safe for file names
RUN_DIR = OUTPUT_DIR / RUN_TAG                                     # output/<RUN_NAME>/
OUTPUT_EXCEL = RUN_DIR / f"{RUN_TAG}_{OUTPUT_EXCEL_NAME}"          # output/<RUN_NAME>/<RUN_NAME>_PeakCatcher_results.xlsx
PLOTS_DIR = RUN_DIR / PLOTS_FOLDER_NAME                            # output/<RUN_NAME>/spectra_plots/

# =============================================================================
# 3. ANALYTICAL PARAMETERS
# =============================================================================

TOLERANCE_RT_MINUTES = 0.2   # retention time window around the target RT (min)
TOLERANCE_PPM = 5.0          # m/z tolerance (ppm)
