"""
PeakCatcher - targeted search of compounds in LC-MS (.mzML) data
=================================================================

How to run (from any folder):
    python PeakCatcher/PeakCatcher.py

Before running, check the paths and parameters in config.py
(by default, it reads input/targets_table.xlsx and the .mzML files in input/mzML/).

Output (one folder per run, named after RUN_NAME in config.py):
    output/<RUN_NAME>/
    ├── <RUN_NAME>_PeakCatcher_results.xlsx : one row per target, with detection status,
    │                                         ppm error, halogen diagnosis, adducts and isotopes
    └── spectra_plots/                      : one SVG spectrum per detected target
"""

import gc
import sys
import pandas as pd

import config
from utilities.databases import load_databases
from utilities.ms_core import get_file_path, load_ms1_scans, find_best_scan, extract_main_peak
from utilities.analysis import check_adducts, halogen_diagnosis, manual_isotopic_envelope, full_isotope_analysis
from utilities.visualization import plot_xcalibur_style

REQUIRED_TARGET_COLUMNS = ["Target", "Sample", "mz", "rt"]


def check_inputs():
    """Stops with a clear message if an input file or folder is missing."""
    missing = [p for p in (config.TARGET_TABLE, config.ADDUCTS_TABLE, config.ISOTOPES_TABLE)
               if not p.exists()]
    if missing:
        print("[!] The following files/folders were not found:")
        for p in missing:
            print(f"    - {p}")
        print("    Check the paths in config.py.")
        sys.exit(1)

    # Create the .mzML input folder if it does not exist yet
    if not config.FOLDER_MZML.is_dir():
        config.FOLDER_MZML.mkdir(parents=True, exist_ok=True)
        print(f"[*] Created the input folder: {config.FOLDER_MZML}")
    if not any(f.suffix.lower() == ".mzml" for f in config.FOLDER_MZML.iterdir()):
        print(f"[!] No .mzML files found in {config.FOLDER_MZML}")
        print("    Copy your .mzML files to this folder and run PeakCatcher again.")
        sys.exit(1)


def main():
    print("🚀 Starting PeakCatcher...")
    check_inputs()

    # 1. Load reference tables and targets
    df_adducts, isotope_masses = load_databases(config.ADDUCTS_TABLE, config.ISOTOPES_TABLE)
    df_targets = pd.read_excel(config.TARGET_TABLE)

    missing_cols = [c for c in REQUIRED_TARGET_COLUMNS if c not in df_targets.columns]
    if missing_cols:
        print(f"[!] The targets table is missing the column(s): {', '.join(missing_cols)}")
        sys.exit(1)

    targets_by_sample = df_targets.groupby("Sample")

    # Column headers with the exact isotope mass differences
    col_13C = f"Isotope_13C (ref:+{isotope_masses['13C']:.5f} | ab:1.1%)"
    col_15N = f"Isotope_15N (ref:+{isotope_masses['15N']:.5f} | ab:0.37%)"
    col_18O = f"Isotope_18O (ref:+{isotope_masses['18O']:.5f} | ab:0.20%)"
    col_34S = f"Isotope_34S (ref:+{isotope_masses['34S']:.5f} | ab:4.21%)"

    plots_dir = config.PLOTS_DIR
    config.RUN_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Run '{config.RUN_NAME}': results will be saved in {config.RUN_DIR}")
    final_results = []

    # 2. Process sample by sample (one .mzML file at a time)
    for sample_name, sample_info in targets_by_sample:
        file_path, file_name = get_file_path(sample_name, config.FOLDER_MZML)
        if not file_path:
            continue

        print(f"\n📂 Opening: {file_name} -> {len(sample_info)} targets.")
        ms1_scans = load_ms1_scans(file_path)

        for _, row in sample_info.iterrows():
            target_id = row["Target"]
            target_mz = float(row["mz"])
            target_rt = float(row["rt"])

            report = {
                "Target": target_id, "Sample": file_name,
                "Target_m/z": target_mz, "Target_RT": target_rt,
                "Status": "Not Found", "Detected_m/z": None,
                "Main_Intensity": None, "Error_ppm": None,
                "Halogen_Diagnosis": "None",
                "Adducts_Found": "",
                "Manual_Isotopic_Envelope": "",
                "Isotope_Details": "",
                col_13C: "Not detected",
                "Estimated_Carbons": None,
                col_15N: "Not detected",
                col_18O: "Not detected",
                col_34S: "Not detected",
                "Info": row.get("Info", ""),
            }

            # Peak picking: most intense scan for the target inside the RT window
            best_scan = find_best_scan(
                ms1_scans, target_rt, config.TOLERANCE_RT_MINUTES, target_mz, config.TOLERANCE_PPM
            )

            if best_scan:
                det_mz, det_int = extract_main_peak(best_scan, target_mz, config.TOLERANCE_PPM)

                if det_mz:
                    mz_arr, int_arr = best_scan["mz_array"], best_scan["int_array"]
                    report["Status"] = "Found"
                    report["Detected_m/z"] = det_mz
                    report["Main_Intensity"] = det_int
                    report["Error_ppm"] = (abs(det_mz - target_mz) / target_mz) * 1_000_000

                    plot_xcalibur_style(mz_arr, int_arr, det_mz, file_name, target_id, plots_dir)

                    report["Halogen_Diagnosis"] = halogen_diagnosis(
                        det_mz, det_int, mz_arr, int_arr, config.TOLERANCE_PPM, isotope_masses
                    )
                    report["Adducts_Found"] = check_adducts(
                        det_mz, mz_arr, config.TOLERANCE_PPM, df_adducts
                    )
                    report["Manual_Isotopic_Envelope"] = manual_isotopic_envelope(
                        det_mz, det_int, mz_arr, int_arr
                    )
                    report.update(full_isotope_analysis(
                        det_mz, det_int, mz_arr, int_arr, config.TOLERANCE_PPM, isotope_masses
                    ))

            final_results.append(report)

        # 3. Free memory before opening the next file
        del ms1_scans
        gc.collect()

    # 4. Export results
    print("\n💾 Exporting results...")
    output_excel = config.OUTPUT_EXCEL
    pd.DataFrame(final_results).to_excel(output_excel, index=False)

    n_found = sum(r["Status"] == "Found" for r in final_results)
    print(f"✅ Done! {n_found}/{len(final_results)} targets found.")
    print(f"   Results: {output_excel}")
    print(f"   Spectra: {plots_dir}")


if __name__ == "__main__":
    main()
