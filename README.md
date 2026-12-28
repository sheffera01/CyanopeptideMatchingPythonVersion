# CyanoPeptideMatching (CPM) Python Version

This project provides an analytical workflow for analyzing LC-MS/MS mass spectrometry files (mzML format) for the rapid screening, putative identification, and classification of cyanobacterial secondary metabolites. CPM utilizes diagnostic-ion-guided MS/MS querying for specific cyanopeptide classes, precursor-level feature consolidation, adduct-feature relationship mapping, and database-assisted matching to CyanoMetDB.

The workflow employs the MassQL query language to perform flexible, reproducible searches across MS/MS spectra based on class-specific diagnostic product ions, mass tolerances, and retention time windows.

CPM supports relative trend analysis by extracting MS1 chromatographic signals directly from user-provided LC-MS/MS datasets. Extracted ion chromatograms (EICs) are generated for matched precursor features, and area under the curve (AUC) values are computed to provide relative abundance estimates. A user-defined reference ion enables normalization of MS1 AUC values across samples, facilitating relative comparison of feature abundances.

## Technologies used

- ProteoWizard (conversion of raw mass spectrometry files to mzML format)
- Python 3.13
- MassQL
- CyanoMetDB

## Supported cyanopeptide classes

| Class tag | Cyanopeptide class            |
| --------- | ----------------------------- |
| AR        | Aeruginosins                  |
| AB        | Anabaenopeptins               |
| MC        | Microcystins                  |
| MP        | Cyanopeptolins (micropeptins) |
| MG        | Microginins                   |
| ALL       | All five supported classes    |

# Getting Started

## Prerequisites

- Python 3.13 is recommended.
- Git must be installed and accessible from the terminal.
- LC-MS/MS data must be converted to mzML format.
- A metadata CSV file should be provided when performing metadata-dependent processing, such as blank filtering and batch correction.

Python dependencies are defined in `pyproject.toml` and are installed automatically when installing CPM. A separate MassQL environment is not required.

## Linux/macOS

<details>
<summary>Click to expand for information on how to set up CPM!</summary>

### Install micromamba

Open a terminal and run:

```bash
cd ~
curl -Ls https://micro.mamba.pm/install.sh | bash
```

Restart the terminal after installation and shell initialization.

### Create the CPM environment

```bash
micromamba create -n cpm python=3.13 pip -c conda-forge -y
```

### Activate the environment

```bash
micromamba activate cpm
```

### Check the Python version

```bash
python --version
```

### Upgrade installation tools

```bash
python -m pip install --upgrade pip setuptools wheel
```

### Install CPM

```bash
python -m pip install --no-cache-dir \
  "git+https://github.com/sheffera01/CyanopeptideMatchingPythonVersion.git@package"
```

### For future logins

```bash
micromamba activate cpm
```

### Update CPM from GitHub

```bash
python -m pip install --no-cache-dir --force-reinstall \
  "git+https://github.com/sheffera01/CyanopeptideMatchingPythonVersion.git@package"
```

### Run CPM

```bash
cpm \
  --class-tag MC \
  --files /path/to/filename1.mzML \
          /path/to/filename2.mzML \
  --metadata /path/to/metadata.csv \
  --output-root /path/to/results \
  --blank-filter \
  --batch-correct
```

Alternatively, analyze mzML files within a directory:

```bash
cpm \
  --class-tag ALL \
  --input-dir /path/to/mzml \
  --metadata /path/to/metadata.csv \
  --output-root /path/to/results \
  --blank-filter \
  --batch-correct
```

Blank filtering and batch correction are optional.

</details>

## Windows

<details>
<summary>Click to expand for information on how to set up CPM!</summary>

### Install micromamba

Open PowerShell and run:

```powershell
cd $HOME
Invoke-WebRequest -Uri https://micro.mamba.pm/api/micromamba/win-64/latest -OutFile micromamba.tar.bz2
tar xf micromamba.tar.bz2
.\Library\bin\micromamba.exe shell init -s powershell -r "$HOME\micromamba"
```

Close PowerShell and reopen it.

### Create the CPM environment

```powershell
micromamba create -n cpm python=3.13 pip -c conda-forge -y
```

### Activate the environment

```powershell
micromamba activate cpm
```

### Check the Python version

```powershell
python --version
```

### Upgrade installation tools

```powershell
python -m pip install --upgrade pip setuptools wheel
```

### Install CPM

```powershell
python -m pip install --no-cache-dir "git+https://github.com/sheffera01/CyanopeptideMatchingPythonVersion.git@package"
```

### For future logins

```powershell
micromamba activate cpm
```

### Update CPM from GitHub

```powershell
python -m pip install --no-cache-dir --force-reinstall "git+https://github.com/sheffera01/CyanopeptideMatchingPythonVersion.git@package"
```

### Run CPM

```powershell
cpm `
  --class-tag MC `
  --files "C:\path\to\filename1.mzML" `
          "C:\path\to\filename2.mzML" `
  --metadata "C:\path\to\metadata.csv" `
  --output-root "C:\path\to\results" `
  --blank-filter `
  --batch-correct
```

Blank filtering and batch correction are optional.

</details>

The analytical workflow used for the manuscript was run on Linux. Windows installation and execution was validated. The macOS installation instructions have not been independently validated.

## Help function in CPM

To display all available command-line arguments and usage information, run:

```bash
cpm --help
```

<details>
<summary>Click to expand CPM command-line help</summary>

```text
usage: cpm [-h] --class-tag {AB,MC,AR,MP,MG,ALL}
           [--input-dir INPUT_DIR] [--files [FILES ...]]
           [--pattern PATTERN] [--metadata METADATA]
           [--CyanoMetDBLibrary CYANOMETDBLIBRARY]
           [--ms1-points-file MS1_POINTS_FILE]
           [--output-root OUTPUT_ROOT] [--tol TOL]
           [--polarity POLARITY] [--rt-min RT_MIN]
           [--rt-max RT_MAX] [--ref-rt-min REF_RT_MIN]
           [--ref-rt-max REF_RT_MAX] [--ref-mz REF_MZ]
           [--ref-tol REF_TOL] [--blank-filter]
           [--batch-correct] [--tol-da TOL_DA]
           [--extract-ms1] [--mz-round MZ_ROUND]
           [--intensity-min INTENSITY_MIN]
           [--assume-time-unit ASSUME_TIME_UNIT]
           [--merge-tol-mz MERGE_TOL_MZ]
           [--merge-tol-rt MERGE_TOL_RT]
           [--min-diagnostic-ions MIN_DIAGNOSTIC_IONS]
           [--fragment-tol-mz FRAGMENT_TOL_MZ]
           [--save-all-adduct-connections]
           [--save-cyanometdb-excel]
           [--save-raw-unknown-heatmap]

Cyanopeptide pipeline CLI

options:
  -h, --help
                        show this help message and exit
  --class-tag {AB,MC,AR,MP,MG,ALL}
                        Which class to run
  --input-dir INPUT_DIR
                        Directory containing mzML files
  --files [FILES ...]
                        Explicit list of mzML files
  --pattern PATTERN
                        Glob pattern for mzML discovery inside --input-dir
  --metadata METADATA
  --CyanoMetDBLibrary CYANOMETDBLIBRARY
                        CyanoMetDB library Excel file
                        (default: bundled CyanoMetDB_Version03.xlsx)
  --ms1-points-file MS1_POINTS_FILE
  --output-root OUTPUT_ROOT
  --tol TOL
  --polarity POLARITY
  --rt-min RT_MIN
  --rt-max RT_MAX
  --ref-rt-min REF_RT_MIN
  --ref-rt-max REF_RT_MAX
  --ref-mz REF_MZ
  --ref-tol REF_TOL
  --blank-filter
  --batch-correct
  --tol-da TOL_DA
  --extract-ms1
  --mz-round MZ_ROUND
  --intensity-min INTENSITY_MIN
  --assume-time-unit ASSUME_TIME_UNIT
  --merge-tol-mz MERGE_TOL_MZ
  --merge-tol-rt MERGE_TOL_RT
  --min-diagnostic-ions MIN_DIAGNOSTIC_IONS
  --fragment-tol-mz FRAGMENT_TOL_MZ
  --save-all-adduct-connections
                        Also export all candidate adduct connections
                        for auditing.
  --save-cyanometdb-excel
                        Also export RAW and CLEAN CyanoMetDB Excel
                        workbooks.
  --save-raw-unknown-heatmap
                        Also save the RAW unknown-feature heatmap
                        (CLEAN remains enabled).
```

</details>

Default analytical parameter values and additional customization
instructions are provided below.

## Metadata file

An example metadata file is provided in the repository: [CPM example metadata](CPM%20example%20metadata%20-%20Sheet1.csv).

The metadata CSV includes the following columns:

| Column        | Description                                 |
| ------------- | ------------------------------------------- |
| `filename`    | mzML filename, including the file extension |
| `sample_type` | Sample classification (`sample` or `blank`) |
| `batch`       | Analytical batch identifier                 |

Example:

```csv
filename,sample_type,batch
sample_01.mzML,sample,1
sample_02.mzML,sample,1
sample_03.mzML,sample,1
blank_01.mzML,blank,1
sample_04.mzML,sample,2
```

Filenames need to correspond to the mzML files supplied to CPM.

## CyanoMetDB library

CPM uses the bundled `CyanoMetDB_Version03.xlsx` library by default.

An alternative compatible library can be supplied using:

```bash
--CyanoMetDBLibrary /path/to/CyanoMetDB.xlsx
```

## Customizing CPM analytical parameters

The following parameters can be adjusted directly through the command-line interface without modifying Python source code (use cpm --help for all adjustable parameters)

### Diagnostic product ion searching, feature consolidation, and database matching

| Parameter                              | Command-line argument   | Default          |
| -------------------------------------- | ----------------------- | ---------------- |
| General m/z tolerance                  | `--tol`                 | 0.01 Da          |
| MS/MS diagnostic product ion tolerance | `--fragment-tol-mz`     | Value of `--tol` |
| CyanoMetDB matching tolerance          | `--tol-da`              | 0.05 Da          |
| Minimum diagnostic product ion flags   | `--min-diagnostic-ions` | 2                |
| Precursor m/z consolidation tolerance  | `--merge-tol-mz`        | 0.01 Da          |
| Retention time consolidation tolerance | `--merge-tol-rt`        | 0.2 min          |
| Minimum retention time                 | `--rt-min`              | 2.0 min          |
| Maximum retention time                 | `--rt-max`              | 25.0 min         |
| Ionization polarity                    | `--polarity`            | POSITIVE         |

Example:

```bash
cpm \
  --class-tag MC \
  --input-dir /path/to/mzml \
  --output-root /path/to/results \
  --tol 0.01 \
  --fragment-tol-mz 0.005 \
  --tol-da 0.05 \
  --merge-tol-mz 0.01 \
  --merge-tol-rt 0.2 \
  --min-diagnostic-ions 2
```

The `--fragment-tol-mz` argument allows the MS/MS diagnostic product ion tolerance to be adjusted independently of the MS1 AUC integration m/z tolerance. If omitted, the value of `--tol` is used.

### MS1 extraction and quantification

| Parameter                            | Command-line argument | Default  |
| ------------------------------------ | --------------------- | -------- |
| MS1 AUC integration m/z tolerance    | `--tol`               | 0.01 Da  |
| Minimum MS1 extraction intensity     | `--intensity-min`     | 0.0      |
| MS1 m/z rounding                     | `--mz-round`          | None     |
| Assumed retention time unit          | `--assume-time-unit`  | min      |
| Previously extracted MS1 points file | `--ms1-points-file`   | None     |
| Explicit MS1 extraction flag         | `--extract-ms1`       | Disabled |

### Reference ion normalization

| Parameter                            | Command-line argument | Default |
| ------------------------------------ | --------------------- | ------- |
| Reference ion m/z                    | `--ref-mz`            | None    |
| Reference ion m/z tolerance          | `--ref-tol`           | 0.01 Da |
| Reference ion minimum retention time | `--ref-rt-min`        | None    |
| Reference ion maximum retention time | `--ref-rt-max`        | None    |

Reference ion parameters should be selected based on the analytical dataset. Reference ion normalization is used for relative abundance comparisons and does not perform retention time alignment.

### Quality control

| Parameter        | Command-line argument | Default  |
| ---------------- | --------------------- | -------- |
| Blank filtering  | `--blank-filter`      | Disabled |
| Batch correction | `--batch-correct`     | Disabled |

### Optional output files

| Command-line argument           | Description                                                           |
| ------------------------------- | --------------------------------------------------------------------- |
| `--save-all-adduct-connections` | Export all candidate adduct connections for auditing                  |
| `--save-cyanometdb-excel`       | Export RAW and CLEAN CyanoMetDB Excel workbooks (csv is always saved)                      |
| `--save-raw-unknown-heatmap`    | Save the RAW unknown-feature heatmap in addition to the CLEAN heatmap |

## Advanced source-code customization for modification of CPM. 

The following modifications require editing the CPM source code.

### Adding more diagnostic product ions

In `cpm/cpm.py`:

- Edit the class-specific `IONS` list in `CLASS_CONFIGS`.
- Add the corresponding diagnostic ion label to `ION_TO_LABEL`.

Both definitions MUST be updated.

### Blank ratio threshold

In `cpm/cpm.py`, edit:

```python
blank_ratio_thresh=3.0
```

The default threshold retains features with a sample-to-blank ratio of at least 3x when the blank statistic is positive.

### Adduct additions

In `cpm/adduct_finder.py`, edit the `DEFAULT_DELTAS` dictionary to add or modify adduct mass differences.

### MS1 AUC retention time padding

In `cpm/cpm.py`, edit:

```python
rt_pad=0.25
```

The default retention time padding is 0.25 min on either side of the feature retention time range.

Source-code modifications require the modified package to be used or reinstalled before running CPM. Command-line parameter adjustments DO NOT require source-code modification or reinstallation.

## Interpretation of CPM results

CPM provides diagnostic-ion-guided suspect screening, consolidated precursor features, database-assisted putative annotations, and relative MS1 abundance estimates.

Consolidated precursor features do not necessarily represent distinct chemical structures. Multiple CyanoMetDB candidates may be associated with a single feature, and unannotated features should not be interpreted as confirmed novel compounds.

Additional structural characterization are required to establish compound identities.

## Manuscript reproducibility

Analysis scripts, numerical results, and reproducibility instructions associated with the manuscript's parameter sensitivity analysis and GNPS comparison are available in a separate repository:

[CPM-Manuscript](https://github.com/ShermanLab-UM/CPM-Manuscript)

The manuscript repository also documents the software environment used for these analyses.

## Acknowledgements

We are grateful for support from the National Institute of Environmental Health Sciences (NIEHS) of the NIH under award numbers 5P01ES028939-02 and R21ES033758 (M.J.B.) and the National Science Foundation (NSF) under award number OCE-1840715, T32 GM140223 Pharmacological Sciences Training Program (S. L. H.), the National Institute of Health (NIH) F31 1F31ES036421-01 (L.N.H.), the National Institute of Health (NIH) F31 1F31AI186432-01 (K.L.L.) We thank the United States Geological Survey (USGS) and NOAA/GLERL for providing access to environmental metabolomics datasets used in this study.
