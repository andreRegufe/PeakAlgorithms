"""Loads the reference tables (adducts and isotopes) used by PeakCatcher."""

import pandas as pd

# Isotopes whose mass differences are used in the analysis
REQUIRED_ISOTOPES = ["13C", "15N", "18O", "34S", "37Cl", "81Br"]


def load_databases(adducts_path, isotopes_path):
    """
    Returns:
        df_adducts     : adducts table filtered to positive ionisation mode
        isotope_masses : dict {isotope: mass difference to the monoisotopic peak (Da)}
    """
    print("Loading reference tables...")

    # Adducts (only positive mode is used, since targets are [M+H]+ ions)
    df_adducts = pd.read_excel(adducts_path)
    df_adducts = df_adducts[df_adducts["Ion_Mode"] == "Positive"]

    # Isotopes
    df_isotopes = pd.read_excel(isotopes_path)

    isotope_masses = {}
    for isotope in REQUIRED_ISOTOPES:
        match = df_isotopes.loc[df_isotopes["Isotope"] == isotope, "Mass_Diff_From_Monoisotopic"]
        if match.empty:
            raise ValueError(f"Isotope '{isotope}' not found in {isotopes_path}")
        isotope_masses[isotope] = float(match.values[0])

    return df_adducts, isotope_masses
