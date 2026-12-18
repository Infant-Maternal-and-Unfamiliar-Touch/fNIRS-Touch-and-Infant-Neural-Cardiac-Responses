# Whose Touch Is It? Infant Cortical and Cardiac Responses to Perceived Maternal and Unfamiliar Touch
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25388947.svg)](https://doi.org/10.5281/zenodo.25388947)

**Authors**: *Camila Fragoso Ribeiro, Lívia Branco Campos, Isabela Macen Petrovitch de
Oliveira, Isabella Germinhasi Francischelli, Valentina Franco Gomes, Borja Blanco, Sarah
Lloyd-Fox, Rogério de Oliveira, Sergio Luiz Novi, Rickson Coelho Mesquita, Ana
Alexandra Caldas Osório*

**Corresponding author**: Camila Fragoso Ribeiro – camimomila@gmail.com

---

Repository containing partial analysis scripts, pipeline documentation, sample raw recordings, and final result tables for the paper ***"Whose Touch Is It? Infant Cortical and Cardiac Responses to Perceived Maternal and Unfamiliar Touch"***.

<br>
<br>

## Code & Data Availability Notice (Partial Availability)

This repository provides **partial code availability** alongside complete processed result tables and a raw data sample. The MATLAB scripts shared here contain the core methodological implementations (excerpts cleaned from working laboratory scripts) corresponding to *Data Analysis* section of the paper. They are intended for **methodological transparency and inspection** rather than automated execution, as the full local preprocessing environment relies on institutional directory structures, custom `.lob` data wrappers, and external HomER2 / `fNIRS_toolbox` dependencies. Complete channel-, ROI-, and cardiac-level result tables (`data/results/`) are provided so all group-level statistical findings reported in the manuscript can be independently verified. 

The data are not publicly available because participants did not consent to public data sharing (CAEE: 02631818.1.0000.0084). Altought, access to the complete working scripts and full de-identified dataset can be provided upon reasonable request to the corresponding author, subject to institutional ethics approval and data-sharing restrictions.

## Overview

This study investigates how 6-month-old infants process CT-targeted affective touch delivered by either their mother or an unfamiliar woman, combining functional near-infrared spectroscopy (fNIRS) neural responses (28 channels, *N* = 55) with fNIRS-derived cardiac estimates (heart rate and heart rate variability, *N* = 52).

**Keywords**: Maternal Touch; C-Tactile afferents; fNIRS; Heart Rate; Infancy

## Analysis Pipeline  

```text
Raw Recordings (.nirs / .lob) + Validated Triggers (MC_triggers)
   │
   ▼
[step00_preProcessing_Combine_Records_and_Triggers.m]
   • Combine individual files, fix negative intensities, map Mother (col 1) & Unfamiliar (col 2) triggers
   │
   ▼
[step01_OD_Motion_Correction_to_Concentrations.m]
   • Convert intensity → Optical Density (OD)
   • Motion correction: TDDR + Wavelet decomposition (IQR = 1)
   • Convert OD → HbO / HbR concentrations (modified Beer–Lambert law, DPF = 6)
   │
   ├──────────────────────────────────────────────────────────────┐
   │ (Neural branch: 0.5 Hz low-pass filter + linear detrending)  │ (Cardiac branch: prior to 0.5 Hz low-pass)
   ▼                                                              ▼
[step02_Channel_and_Subject_Selection_by_SCI.m]         [step06_HR_HRV.m]
   • Compute Scalp Coupling Index (1.33–3.0 Hz)            • Bandpass filter HbO (1.5–4.0 Hz, 4th-order Butterworth)
   • Exclude channels with SCI < 0.7                       • Remove spikes (> 5 × MAD)
   • Exclude infants with < 2/3 good channels (N = 55)     • Welch PSD (10 s window, 0.1 s step) → HR median & HRV (P95 − P5)
   │                                                       • Paired t-tests Mother vs. Unfamiliar (N = 52)
   ├──────────────────────────────┐                               │
   ▼                              ▼                               ▼
[step03_Block-averaged_HR_and_Cohen.m]   [step04_Block_concatenation_and_GLM_analysis.m]   data/results/6MBB_HRV.xlsx
   • Block-averaged HRF (−3 to +25 s)       • Mean-align & concatenate task blocks           figures/HRV.png
   • Channel-level Cohen's d                • GLM with AR prewhitening + IRLS robust fit
   │                                        • Subject & group contrast (Mother > Unfamiliar)
   ▼                                        │
data/results/6MBB_HRF_Active_Cohen.xlsx     ▼
                                         data/results/6MBB_betas_GLM.xlsx
                                            │
                                            ▼
                                         [step05_ROI-level_and_GLM_contrast.m]
                                            • Aggregate channels into anatomical ROIs (L, R, Bilateral)
                                            • Weighted linear regression & one-tailed group t-tests
                                            │
                                            ▼
                                         data/results/6MBB_betas_GLM_by_ROI.xlsx
```

## Repository Content

```text
.
├── README.md
├── CODEBOOK.md                 # Description of all variables, sheets, and ROI mappings
├── CITATION.cff                # Citation metadata for GitHub / Zenodo DOI
├── LICENSE                     # Licensing terms for code and data
├── scripts/
│   ├── step00_preProcessing_Combine_Records_and_Triggers.m
│   ├── step01_OD_Motion_Correction_to_Concentrations.m
│   ├── step02_Channel_and_Subject_Selection_by_SCI.m
│   ├── step03_Block-averaged_HR_and_Cohen.m
│   ├── step04_Block_concatenation_and_GLM_analysis.m
│   ├── step05_ROI-level_and_GLM_contrast.m
│   ├── step06_HR_HRV.m
│   └── helpers/
│       ├── ComputeScalpCouplingIndex_by_block.m
│       ├── GLM_Stats_Contrast.m
│       ├── GLM_WithPrewhiteningRobustFit.m
│       ├── channels_names.xlsx
│       ├── cw_nirs.m
│       └── ROI.xlsx
├── data/
│   ├── sample/                 # synthetic sample recordings for 1 infants (.nirs / .lob)
│   │   └── sample_synthetic_001.nirs / .lob
│   └── results/                # Final computed tables reported in the manuscript
│       ├── 6MBB_HRF_Active_Cohen.xlsx
│       ├── 6MBB_betas_GLM.xlsx
│       ├── 6MBB_betas_GLM_by_ROI.xlsx
│       └── 6MBB_HRV.xlsx
└── figures/
    └── HRV.png                 # Group comparison of HRV (P95 − P5) between conditions
```

## Software & Dependencies

- MATLAB (with Signal Processing, Statistics and Machine Learning, and Wavelet Toolboxes)
- HomER2 & custom fNIRS_toolbox routines (e.g., hmrMotionCorrectTDDR_adapted, fnirs class, WeightLinearGroupAnalysis)

