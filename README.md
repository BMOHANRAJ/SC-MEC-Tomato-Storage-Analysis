# SC-MEC: Storage-Condition-Aware Multimodal Evidence Consistency

**Manuscript:** *Storage-Condition-Aware Temporal Analysis of Multimodal Sensor Evidence in Tomato Storage*

This repository contains the analysis code, reproducible notebook, input CSV files, generated figures, and supplementary result tables supporting the SC-MEC retrospective analysis of tomato-storage measurements.

## Repository contents

```text
SC_MEC_GitHub_Repository/
├── code/
│   └── run_sc_mec.py
├── data/
│   ├── Dataframe_ML_complete.csv
│   └── Dataframe_continous.csv
├── figures/
│   └── Figure2–Figure8 PNG files
├── notebooks/
│   └── SC_MEC_Reproducible_Analysis.ipynb
├── supplementary/
│   ├── results/       # Machine-readable analysis outputs
│   └── tables/        # Supplementary Tables S1 and S2
├── CITATION.cff
├── LICENSE-CODE.txt
└── requirements.txt
```

## Data source and attribution

The two input CSV files are derived from the publicly available tomato-storage dataset deposited by Senge, Kaltenecker, and Krupitzer in Zenodo:

- **Dataset DOI:** https://doi.org/10.5281/zenodo.15469472
- **Repository record:** https://zenodo.org/records/15469472
- **Dataset license:** Creative Commons Attribution 4.0 International (CC BY 4.0), as stated in the repository record.

Please cite the original dataset and its associated publication when reusing the data:

Senge, J. M., Kaltenecker, F., & Krupitzer, C. (2025). *Integrating Sensor Data, Laboratory Analysis, and Computer Vision in Machine Learning-Driven E-Nose Systems for Predicting Tomato Shelf Life*. **Chemosensors, 13**(7), 255. https://doi.org/10.3390/chemosensors13070255

The repository includes the two structured CSV files required to reproduce this analysis. It does **not** redistribute the original 1.4 GB image archive. Users who need the image data should obtain it directly from the Zenodo record.

## Dataset files

| File | Role in this analysis |
|---|---|
| `data/Dataframe_ML_complete.csv` | Independently sampled observations used for exploratory scenario-level comparisons. |
| `data/Dataframe_continous.csv` | Repeated measurements used to examine nine specimen-level temporal trajectories. |

The CSV files use semicolon delimiters. The analysis script reads them accordingly.

### Important interpretation notes

- The two datasets are analysed separately and are not merged.
- The independent-observation dataset contains 52 rows. Sample ID labels are reused across storage scenarios; they must not be assumed to identify the same physical tomato across scenarios.
- The original sampling protocol should be consulted to confirm the independence of observations before interpreting the pooled Kruskal–Wallis tests inferentially.
- The repeated-measurement dataset contains nine scenario-specific trajectories. Consecutive intervals within a trajectory are nested observations, not independent biological replicates.
- MQ sensor variables are Rs/R0 response ratios. They are not direct VOC concentrations and do not identify individual chemical compounds.
- The analysis is descriptive and exploratory. It does not validate freshness classification, spoilage detection, microbial status, or remaining-shelf-life prediction.

## Software requirements

- Python 3.10 or later
- Packages listed in `requirements.txt`

Install dependencies:

```bash
python -m venv .venv
# Windows PowerShell:
.venv\Scripts\Activate.ps1
# macOS/Linux:
source .venv/bin/activate

python -m pip install --upgrade pip
pip install -r requirements.txt
```

## Reproduce the analysis

Run from the repository root:

```bash
python code/run_sc_mec.py
```

The script writes machine-readable CSV outputs to `supplementary/results/` and figures to `figures/`.

To run the notebook:

```bash
jupyter notebook notebooks/SC_MEC_Reproducible_Analysis.ipynb
```

For notebook execution, set the notebook working directory to the repository root before running all cells.

## Main analytical outputs

The reproducible workflow includes:

1. Dataset integrity and storage-day coverage checks.
2. Weight-loss derivation from initial and current mass.
3. Temporal trajectories for weight loss, CIELAB colour variables, and MQ sensor-response channels.
4. Pooled Kruskal–Wallis comparisons across the three storage scenarios for 16 variables, with Benjamini–Hochberg adjustment.
5. Specimen-level Spearman correlations based on consecutive changes.
6. Directional same-sign fractions, excluding zero-change intervals.
7. Seven results figures (Figures 2–8) and supplementary CSV tables.

The Kruskal–Wallis tests are pooled across storage days; they are not day-adjusted tests and do not establish pairwise scenario differences. The analysis code preserves this exploratory approach and its interpretation caveats.

## Supplementary tables

- **Supplementary Table S1:** Sensor-wise cross-modal correlation summaries.
- **Supplementary Table S2:** Directional same-sign fractions, including specimen-level values and scenario summaries.

The `supplementary/results/` directory also contains the underlying analysis outputs for auditability.

## Licensing

- The source tomato dataset is attributed to its original Zenodo deposit and is identified there as CC BY 4.0. Its reuse remains subject to that license and attribution requirements.
- The analysis code in this repository is offered under the MIT License; see `LICENSE-CODE.txt`.
- Generated analysis outputs and figures are provided as research materials accompanying the manuscript. Please cite the manuscript and original dataset when reusing them.

## Contact

For questions about the SC-MEC analysis, contact the corresponding author of the associated manuscript.
