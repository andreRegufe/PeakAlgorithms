"""Isotope, halogen and adduct analysis of a detected peak."""
import numpy as np

def check_adducts(detected_mz, mz_array, tolerance_ppm, df_adducts):
    """
    Warning: This assumes the target is a protonated ion [M+H]+.
    If the target table includes other precursors, that mode must be passed as a variable.
    """
    neutral_mass = detected_mz - 1.007276 
    adducts_str = []
    
    for _, r_ad in df_adducts.iterrows():
        if r_ad['Ion name'] == "[M+H]+": continue
        
        theoretical_mz = (neutral_mass * r_ad['Mult']) + r_ad['Mass']
        tol_adduct = (theoretical_mz * tolerance_ppm) / 1_000_000
        idx_ad = np.where((mz_array >= theoretical_mz - tol_adduct) & (mz_array <= theoretical_mz + tol_adduct))[0]
        
        if len(idx_ad) > 0: 
            adducts_str.append(r_ad['Ion name'])
            
    return ", ".join(adducts_str) if adducts_str else "None"

def halogen_diagnosis(detected_mz, detected_int, mz_array, int_array, tolerance_ppm, isotope_masses):
    """Identifies Cl/Br isotope patterns by comparing measured and theoretical abundances."""
    diff_37Cl = isotope_masses['37Cl']
    diff_81Br = isotope_masses['81Br']
    diff_Cl2, diff_Cl3 = diff_37Cl * 2, diff_37Cl * 3
    diff_Br2 = diff_81Br * 2
    diff_ClBr = diff_37Cl + diff_81Br

    patterns = {
        "1 Chlorine (Cl)": {"mzs": [diff_37Cl], "abundances": [32.0]},
        "2 Chlorines (Cl2)": {"mzs": [diff_37Cl, diff_Cl2], "abundances": [65.0, 11.0]},
        "3 Chlorines (Cl3)": {"mzs": [diff_37Cl, diff_Cl2, diff_Cl3], "abundances": [98.0, 32.0, 3.0]},
        "1 Bromine (Br)": {"mzs": [diff_81Br], "abundances": [98.0]},
        "2 Bromines (Br2)": {"mzs": [diff_81Br, diff_Br2], "abundances": [195.0, 95.0]},
        "1 Cl + 1 Br": {"mzs": [diff_81Br, diff_ClBr], "abundances": [130.0, 31.0]}
    }
    
    best_match = "None"
    lowest_error = float('inf')
    
    for pattern_name, data in patterns.items():
        measured_abundances = []
        is_valid = True
        
        for diff_mz in data["mzs"]:
            mz_target_iso = detected_mz + diff_mz
            tol_da = (mz_target_iso * tolerance_ppm) / 1_000_000
            idx_enc = np.where((mz_array >= mz_target_iso - tol_da) & (mz_array <= mz_target_iso + tol_da))[0]
            
            if len(idx_enc) > 0:
                idx_max = idx_enc[np.argmax(int_array[idx_enc])]
                abundance = (int_array[idx_max] / detected_int) * 100
                measured_abundances.append(abundance)
            else:
                is_valid = False 
                break
        
        if is_valid:
            total_error = sum(abs(med - theo) for med, theo in zip(measured_abundances, data["abundances"]))
            if total_error < lowest_error and total_error <= 20.0:
                lowest_error = total_error
                best_match = pattern_name
                
    return best_match

def manual_isotopic_envelope(detected_mz, detected_int, mz_array, int_array):
    """Extracts all peaks between +0.5 Da and +6.5 Da with >1% abundance."""
    envelope_str = []
    idx_env = np.where((mz_array >= detected_mz + 0.5) & (mz_array <= detected_mz + 6.5))[0]
    
    for i in idx_env:
        abundance_manual = (int_array[i] / detected_int) * 100
        if abundance_manual >= 1.0: 
            diff_real_manual = mz_array[i] - detected_mz
            envelope_str.append(f"+{diff_real_manual:.4f} ({abundance_manual:.1f}%)")
            
    return " | ".join(envelope_str) if envelope_str else "No peaks > 1%"

def full_isotope_analysis(detected_mz, detected_int, mz_array, int_array, tolerance_ppm, isotope_masses):
    """Calculates 13C, estimates carbons, and logs other heteroatoms with reference headers."""
    
    # Generate dynamic column headers with reference mass and theoretical abundance
    col_13C = f"Isotope_13C (ref:+{isotope_masses['13C']:.5f} | ab:1.1%)"
    col_15N = f"Isotope_15N (ref:+{isotope_masses['15N']:.5f} | ab:0.37%)"
    col_18O = f"Isotope_18O (ref:+{isotope_masses['18O']:.5f} | ab:0.20%)"
    col_34S = f"Isotope_34S (ref:+{isotope_masses['34S']:.5f} | ab:4.21%)"

    iso_results = {
        col_13C: "Not detected",
        "Estimated_Carbons": None,
        col_15N: "Not detected",
        col_18O: "Not detected",
        col_34S: "Not detected",
        "Isotope_Details": ""
    }
    
    # 1. Carbon Estimation (13C)
    mz_13c_theo = detected_mz + isotope_masses['13C']
    tol_13c = (mz_13c_theo * tolerance_ppm) / 1_000_000
    idx_13c = np.where((mz_array >= mz_13c_theo - tol_13c) & (mz_array <= mz_13c_theo + tol_13c))[0]
    
    if len(idx_13c) > 0:
        idx_max = idx_13c[np.argmax(int_array[idx_13c])]
        abundance_13c = (int_array[idx_max] / detected_int) * 100
        diff_13c_real = mz_array[idx_max] - detected_mz
        iso_results[col_13C] = f"+{diff_13c_real:.5f} Da ({abundance_13c:.1f}%)"
        iso_results["Estimated_Carbons"] = round(abundance_13c / 1.1)

    # 2. Other Heteroatoms (N, O, S)
    extra_isotopes = {
        col_15N: isotope_masses['15N'],
        col_18O: isotope_masses['18O'],
        col_34S: isotope_masses['34S']
    }
    
    for iso_name, mass_diff in extra_isotopes.items():
        mz_iso_theo = detected_mz + mass_diff
        tol_iso = (mz_iso_theo * tolerance_ppm) / 1_000_000
        idx_iso = np.where((mz_array >= mz_iso_theo - tol_iso) & (mz_array <= mz_iso_theo + tol_iso))[0]
        
        if len(idx_iso) > 0:
            idx_max_iso = idx_iso[np.argmax(int_array[idx_iso])]
            abundance_iso = (int_array[idx_max_iso] / detected_int) * 100
            diff_real = mz_array[idx_max_iso] - detected_mz
            iso_results[iso_name] = f"+{diff_real:.5f} Da ({abundance_iso:.1f}%)"

    # 3. Detailed Isotope Logging
    found_peaks_str = []
    target_distances = list(isotope_masses.values())
    registered_mzs = []
    
    for dist in target_distances:
        mz_iso_target = detected_mz + dist
        tol_da = (mz_iso_target * tolerance_ppm) / 1_000_000
        idx_found = np.where((mz_array >= mz_iso_target - tol_da) & (mz_array <= mz_iso_target + tol_da))[0]
        
        if len(idx_found) > 0:
            idx_max = idx_found[np.argmax(int_array[idx_found])]
            mz_found = mz_array[idx_max]
            
            if mz_found not in registered_mzs:
                registered_mzs.append(mz_found)
                abundance = (int_array[idx_max] / detected_int) * 100
                diff_real = mz_found - detected_mz
                found_peaks_str.append(f"+{diff_real:.5f} Da ({abundance:.1f}%)")
    
    iso_results["Isotope_Details"] = " | ".join(found_peaks_str) if found_peaks_str else "None"
    
    return iso_results