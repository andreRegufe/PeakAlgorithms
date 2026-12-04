"""Reads .mzML files and finds the target peak in the MS1 spectra."""

import os
import numpy as np
from pyteomics import mzml


def get_file_path(sample_name, folder_mzml):
    """
    Returns the path of '<sample_name>.mzML' inside folder_mzml.
    The extension is matched case-insensitively (.mzML, .mzml, .MZML).
    """
    folder_mzml = str(folder_mzml)
    sample_name = str(sample_name).strip()
    file_name = f"{sample_name}.mzML"
    file_path = os.path.join(folder_mzml, file_name)
    if os.path.exists(file_path):
        return file_path, file_name

    # Fallback: case-insensitive search (useful on Linux, where names are case-sensitive)
    if os.path.isdir(folder_mzml):
        for f in os.listdir(folder_mzml):
            if f.lower() == file_name.lower():
                return os.path.join(folder_mzml, f), f

    print(f"⚠️ File not found: {file_name} (searched in {folder_mzml})")
    return None, None


def get_file_path_triplicates(sample_name, folder_mzml):
    """
    Alternative to get_file_path() for datasets with technical replicates.
    Looks for '<sample_name>_03.mzML'; if missing, falls back to replicate '_02'.
    """
    folder_mzml = str(folder_mzml)
    file_path = os.path.join(folder_mzml, f"{sample_name}_03.mzML")
    if not os.path.exists(file_path):
        backup_path = os.path.join(folder_mzml, f"{sample_name}_02.mzML")
        if os.path.exists(backup_path):
            print(f"⚠️ File _03 not found. Using replicate _02 for {sample_name}.")
            return backup_path, f"{sample_name}_02.mzML"
        return None, None
    return file_path, f"{sample_name}_03.mzML"


def load_ms1_scans(file_path):
    """Loads all MS1 spectra of a file into memory (RAM)."""
    ms1_scans = []
    with mzml.read(str(file_path)) as reader:
        for spectrum in reader:
            if spectrum["ms level"] == 1:
                ms1_scans.append({
                    "rt": spectrum["scanList"]["scan"][0]["scan start time"],
                    "mz_array": spectrum["m/z array"],
                    "int_array": spectrum["intensity array"],
                })
    return ms1_scans


def find_best_scan(ms1_scans, target_rt, tolerance_rt, target_mz, tolerance_ppm):
    """
    Searches the RT window for the scan with the HIGHEST intensity for the
    target m/z. This captures the apex of the chromatographic peak.
    """
    tolerance_mz_da = (target_mz * tolerance_ppm) / 1_000_000
    best_scan = None
    max_intensity = -1

    for scan in ms1_scans:
        if abs(scan["rt"] - target_rt) <= tolerance_rt:
            mz_array = scan["mz_array"]
            int_array = scan["int_array"]
            valid_indices = np.where(
                (mz_array >= target_mz - tolerance_mz_da) & (mz_array <= target_mz + tolerance_mz_da)
            )[0]

            if len(valid_indices) > 0:
                idx = valid_indices[np.argmax(int_array[valid_indices])]
                current_intensity = int_array[idx]

                # The most intense scan in the window becomes the best scan
                if current_intensity > max_intensity:
                    max_intensity = current_intensity
                    best_scan = scan

    return best_scan


def extract_main_peak(scan, target_mz, tolerance_ppm):
    """Returns the exact m/z and intensity of the target in the given scan."""
    mz_array = scan["mz_array"]
    int_array = scan["int_array"]
    tolerance_mz_da = (target_mz * tolerance_ppm) / 1_000_000

    valid_indices = np.where(
        (mz_array >= target_mz - tolerance_mz_da) & (mz_array <= target_mz + tolerance_mz_da)
    )[0]
    if len(valid_indices) > 0:
        target_index = valid_indices[np.argmax(int_array[valid_indices])]
        return mz_array[target_index], int_array[target_index]
    return None, None
