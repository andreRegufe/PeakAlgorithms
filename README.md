<p align="center">
  <img src="docs/images/peakc_logo2.png" alt="PeakC logo" width="600">
</p>

# PeakCatcher & PeakCompare

**Bioinformatic tools for targeted and untargeted LC-MS metabolomics**

This repository contains two Python tools developed in my MSc thesis in Bioinformatics and Computational Biology (Faculty of Sciences, University of Porto). The work was carried out at CIIMAR within the *CyanoBioMe* project (Dr. Adriana Rego). The tools were built to speed up the discovery and comparison of metabolites in large mass spectrometry datasets from cyanobacterial biofilms, but they can be applied to other LC-MS metabolomics studies.

| Tool | Approach | Main question it answers |
|---|---|---|
| **PeakCatcher** | Targeted | *What is in my sample? Which adducts are present? What main isotopes exist and how many?* |
| **PeakCompare** | Untargeted | *Which metabolites differ between my experimental groups?* |

<p align="center">
  <img src="docs/images/peakalgorithms_overview_dark.svg" alt="PeakCatcher and PeakCompare workflow" width="900">
</p>

---

## 🎯 PeakCatcher: targeted compound characterisation

<p align="center">
  <img src="docs/images/peakcatcher_demo.gif" alt="PeakCatcher animation" width="800">
</p>

PeakCatcher reads a list of target ions (*m/z* + retention time) and searches for them in the corresponding `.mzML` files. For each target it:

- finds the apex of the chromatographic peak (most intense MS1 scan inside the RT window)
- reports the detected *m/z*, intensity and mass error (ppm)
- diagnoses **halogenation** (Cl, Br, Cl + Br) by comparing the measured isotope pattern with the theoretical one
- looks for common **adducts** ([M+Na]+, [M+NH4]+, [M+K]+, [2M+H]+, …)
- annotates the **¹³C, ¹⁵N, ¹⁸O and ³⁴S** isotope peaks and estimates the number of carbons
- saves an Xcalibur-style **spectrum plot** (SVG) for every detected target

**Validation:** In the master's thesis, ten environmental cyanobacterial biofilm samples were analysed and PeakCatcher identified a halogenated compound in two samples. The result was confirmed by manual chromatogram inspection in Thermo Fisher Xcalibur Software.

## 📊 PeakCompare: untargeted comparison of metabolomic profiles

<p align="center">
  <img src="docs/images/peakcompare_demo.gif" alt="PeakCompare animation" width="800">
</p>

PeakCompare is a hybrid **MZmine + Python** pipeline. From raw `.mzML` files to the final report, it runs with a single command. It works with any design with at least two conditions, from a simple *control vs treated* comparison to *two monocultures vs several co-cultures*:

1. builds an MZmine batch file for your samples and runs MZmine in headless mode (feature detection, deisotoping, alignment, gap filling)
2. merges features split by detector saturation (*peak splitting*)
3. removes features that are not above the blank, elute too early or are below an intensity threshold
4. compares each **treatment** group against each **reference** group (% change, exclusive features); replicates of the same group are averaged
5. exports an Excel table and relative-abundance plots (PNG + SVG)

**Validation:** In the master's thesis, PeakCompare was applied to a co-culture assay between two cyanobacterial strains at three inoculum ratios, sampled at day 3 and day 14. Combined with a statistical analysis in R (`limma`), it revealed a metabolomic profile characteristic of the co-culture, with metabolites induced or suppressed relative to the monocultures. The current thresholds are optimized for Orbitrap data collection.

---

## ⚙️ Installation

**1. Requirements**
- Python 3.9 or newer (developed and tested with Python 3.9.6; exact package versions are listed in `requirements.txt`)
- [MZmine](https://mzmine.github.io/) 4.x (only for PeakCompare; tested with MZmine 4.10.6). Open MZmine once with its normal window and **log in** before using PeakCompare, because the headless mode needs a registered user.
- `.mzML` files must be **centroided** (e.g. converted with MSConvert using the *Peak Picking* filter), since the MZmine template uses the *Centroid* mass detector.

**2. Download the code and install the Python packages**
```bash
git clone https://github.com/andreRegufe/PeakAlgorithms.git
cd PeakAlgorithms
python3 -m venv venv
source venv/bin/activate        # Windows: venv\Scripts\activate
pip install -r requirements.txt
```
On GitHub you can also click **Code → Download ZIP** instead of `git clone`: extract the ZIP and use `cd PeakAlgorithms-main`.

---

## 🚀 Usage

### PeakCatcher

1. Put your `.mzML` files in `PeakCatcher/input/mzML/`
2. Fill in `PeakCatcher/input/targets_table.xlsx` (an example is included):

   | Target | Sample | mz | rt | Info (optional) |
   |---|---|---|---|---|
   | ID_01 | I_016 | 743.617 | 15.00 | cluster A |

   - `Sample`: name of the `.mzML` file **without** the extension
   - `mz`: *m/z* of the [M+H]+ ion · `rt`: retention time in minutes

   > 💡 **Note:** the `mz` and `rt` values can be obtained with different software tools. In the master's thesis, the targets were selected after a molecular networking analysis in GNPS2, which clustered the data. Since PeakCatcher is a targeted tool, it needs to know where to look in the chromatograms.
3. Run:
   ```bash
   python PeakCatcher/PeakCatcher.py
   ```
4. Each run gets its own folder, named after `RUN_NAME` in `config.py` (e.g. `PeakCatcher/output/Run01/`, `PeakCatcher/output/Run02/`), so previous results are never overwritten. Each run folder contains:
   - `<RUN_NAME>_PeakCatcher_results.xlsx`: one row per target (status, ppm error, halogen diagnosis, adducts, isotopes)
   - `spectra_plots/`: one SVG spectrum per detected target

> ✏️ **Where to change paths and parameters:** `PeakCatcher/config.py` (the only file you need to edit). By default all paths point to the folders above, so nothing needs to change if you keep this structure. If your data is somewhere else, replace `FOLDER_MZML` / `TARGET_TABLE` with the full path. The run name (`RUN_NAME`), the output folder (`OUTPUT_DIR`), the name of the results table and of the plots subfolder, the RT window and the ppm tolerance are also set there. The code in `utilities/` does not need to be edited.

### PeakCompare

1. Put your `.mzML` files in `PeakCompare/input/mzML/`
2. Open `PeakCompare/PeakCompare.py` and edit the **`USER SETTINGS`** section at the top:
   - `SAMPLES`: one line per `.mzML` file and its group, e.g. `"SampleA.mzML": "Control"`. Files with the same group are treated as replicates.
   - `BLANK`: the blank group (`None` if there is no blank)
   - `REFERENCES`: the control / baseline group(s)
   - `TREATMENTS`: the group(s) compared against each reference
   - `EXTRA_COMPARISONS`: optional comparisons between any two groups (`[]` if not needed)
   - `RUN_NAME`: name used in the output files (e.g. `Run01`)
   - `MZMINE_PATH`: only if MZmine is not found automatically

   Examples:
   ```python
   # Two conditions, with replicates and no blank
   SAMPLES = {"C1.mzML": "Control", "C2.mzML": "Control", "T1.mzML": "Treated", "T2.mzML": "Treated"}
   BLANK = None
   REFERENCES = ["Control"]
   TREATMENTS = ["Treated"]
   EXTRA_COMPARISONS = []

   # Two monocultures and one co-culture
   SAMPLES = {"Blank.mzML": "Blank", "A.mzML": "StrainA", "B.mzML": "StrainB", "AB.mzML": "CoCulture"}
   BLANK = "Blank"
   REFERENCES = ["StrainA", "StrainB"]
   TREATMENTS = ["CoCulture"]
   EXTRA_COMPARISONS = []
   ```
   If the file names do not match the `.mzML` files in the input folder, the script lists the files it found and prints a `SAMPLES` block ready to copy.
3. Run:
   ```bash
   python PeakCompare/PeakCompare.py
   ```
4. Each run gets its own folder, named after `RUN_NAME` (e.g. `PeakCompare/output/Run01/`, `PeakCompare/output/Run02/`), so previous results are never overwritten. Use a new `RUN_NAME` for each analysis. Each run folder contains:
   - `<RUN_NAME>_mzmine_feature_matrix.csv`: feature matrix from MZmine
   - `<RUN_NAME>_PeakCompare_results.xlsx`: filtered features and comparisons
   - `<RUN_NAME>_Plot_<treatment>.png/.svg`: relative-abundance shifts vs each reference
   - `<RUN_NAME>_mzmine_batch.mzbatch`: exact MZmine settings used (for reproducibility)

> ✏️ **Where to change paths:** in the `USER SETTINGS` section of `PeakCompare.py`, through `MZMINE_PATH`, `MZML_FOLDER` and `OUTPUT_DIR`.
>
> If the feature matrix of a `RUN_NAME` (inside its run folder) already exists and contains all the samples in `SAMPLES`, MZmine is skipped to save time. If you change `SAMPLES`, MZmine runs again automatically. Set `FORCE_MZMINE = True` to always run MZmine.
>
> The MZmine processing parameters (noise levels, tolerances, …) are in `PeakCompare/mzmine_batch_template.mzbatch`. You can open it in MZmine (*Batch mode → Load*), change the parameters and save it again. Input files and output file are filled in automatically.

**Default MZmine locations searched automatically**

| System | Path |
|---|---|
| macOS | `/Applications/mzmine.app/Contents/MacOS/mzmine` |
| Windows | `C:\Program Files\mzmine\mzmine.exe` |
| Linux | `mzmine` in the PATH, or `/opt/mzmine/bin/mzmine` |
| WSL (Ubuntu on Windows) | `/mnt/c/Program Files/mzmine/mzmine.exe` |

**Using WSL (Ubuntu on Windows)?** PeakCompare detects WSL and converts all paths to the Windows format before sending them to MZmine, so the Windows version of MZmine works directly. In WSL, the Windows drive `C:\` is available as `/mnt/c/`.

---

## 📁 Repository structure

```
├── README.md
├── requirements.txt
├── docs/images/                figure and animations used in this README
├── PeakCatcher/
│   ├── PeakCatcher.py          ▶️ run this file
│   ├── config.py               ✏️ inputs, outputs and parameters (edit here)
│   ├── input/                  targets_table.xlsx + mzML/ (your files)
│   ├── output/                 results (created automatically)
│   │   └── Run01/              one folder per RUN_NAME
│   │       └── spectra_plots/  spectrum plots (SVG)
│   ├── databases/              adducts_table.xlsx, isotopes_table.xlsx
│   └── utilities/              internal code (no need to edit)
└── PeakCompare/
    ├── PeakCompare.py          ▶️ run this file (✏️ edit USER SETTINGS at the top)
    ├── mzmine_batch_template.mzbatch
    ├── input/mzML/             your .mzML files
    └── output/                 results (created automatically)
        ├── Run01/              one folder per RUN_NAME
        └── Run02/
```

Raw data files (`.mzML`) are not included in the repository because of their size.

---

## 📖 Citation

If you use these tools, please cite:

> Regufe, A. F. (2026). *PeakAlgorithms: PeakCatcher and PeakCompare* (Version 1.0) [Computer software]. https://github.com/andreRegufe/PeakAlgorithms

These tools were developed in:

> Regufe, A. F. (2026). *Microbiome Composition and Functioning of Environmental Cyanobacterial Biofilms* [Unpublished master's thesis]. Faculty of Sciences, University of Porto.

## 👤 Author

**André Freitas Regufe**, MSc in Bioinformatics and Computational Biology<br>
CIIMAR – Interdisciplinary Centre of Marine and Environmental Research<br>
FCUP – Faculty of Sciences, University of Porto

Supervision: Adriana Rego, Pedro Nuno Leão and Ana Vieira

## 📄 License

All rights reserved. The code is publicly available for consultation and download; please contact the author before reusing or redistributing it.
