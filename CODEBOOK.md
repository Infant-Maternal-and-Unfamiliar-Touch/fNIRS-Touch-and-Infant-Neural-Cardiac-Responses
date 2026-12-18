# Codebook

This document describes the spreadsheets, sheets, variables, and anatomical mappings stored in `data/results/` and `scripts/helpers/`.

---

## 1. `data/results/6MBB_HRF_Active_Cohen.xlsx`

Channel-level block-averaged Hemodynamic Response Function (HRF) metrics and Cohen's *d* effect sizes comparing task (`]0, 15]` s) against pre-stimulus baseline (`[−3, 0]` s).

* **Sheets:**
  * `Actived Mae`: Maternal touch condition (Stimulus 1).
  * `Actived Estranha`: Unfamiliar woman touch condition (Stimulus 2).

| Column | Type | Description |
| :--- | :--- | :--- |
| `Channel` | String | Source–detector pair and channel index (`S<src>-D<det>-<ch>`, channels 1–28). |
| `HBO S mean` | Float | Group mean HbO concentration during the stimulation window. |
| `HBO B mean` | Float | Group mean HbO concentration during the baseline window. |
| `HBOSstd` | Float | Standard deviation of HbO during the task period (`t > 2` to `15` s) across subjects. |
| `HBOBstd` | Float | Standard deviation of HbO during the baseline period (`−3` to `0` s) across subjects. |
| `dCohen HBO` | Float | Effect size (Cohen's *d*) for HbO task vs. baseline. |
| `dCohen HBR` | Float | Effect size (Cohen's *d*) for HbR task vs. baseline. |
| `ACTIVED` | String | Activation status (`"True"` or `"False"`). |

---

## 2. `data/results/6MBB_betas_GLM.xlsx`

First-level General Linear Model (GLM) regression coefficients (with autoregressive prewhitening and IRLS robust regression) and channel-level Mother vs. Unfamiliar Woman contrasts (*N* = 55).

* **Condition Sheets:** `betas_M` (Mother, all channels), `betas_M_actived` (Mother, significant only), `betas_E` (Unfamiliar, all channels), `betas_E_actived` (Unfamiliar, significant only).

| Column | Type | Description |
| :--- | :--- | :--- |
| `subj` | Integer | Participant numeric ID. |
| `channel` | Integer | fNIRS channel index (1–28). |
| `beta HBO` | Float | GLM $\beta$ coefficient for HbO. |
| `beta HBR` | Float | GLM $\beta$ coefficient for HbR. |
| `p-value-bHBO` | Float | One-tailed *p*-value for HbO activation. |
| `p-value-bHBR` | Float | One-tailed *p*-value for HbR activation. |
| `actived` | Binary (0/1) | `1` if `beta HBO > 0`, `beta HBR < 0`, and both *p*-values $\le 0.05$; `0` otherwise. |

* **Subject-Level Contrast Sheet (`betas_contrast_MC` / `betas_contrast_ME`):**

| Column | Type | Description |
| :--- | :--- | :--- |
| `subj` | Integer | Participant numeric ID. |
| `channel` | Integer | fNIRS channel index (1–28). |
| `beta HBO` / `beta HBR` | Float | Contrast $\beta$ estimate (Mother > Unfamiliar). |
| `cov HBO` / `cov HBR` | Float | Variance/covariance of the contrast estimate (used as inverse-variance weights in ROI analysis). |
| `t contrast HBO` / `t contrast HBR` | Float | Subject-level contrast *t*-statistic ($\beta / \sqrt{\text{cov}}$). |

* **Group-Level Contrast Sheet (`betas_contrast_test_group`):**

| Column | Type | Description |
| :--- | :--- | :--- |
| `channel` | Integer | fNIRS channel index (1–28). |
| `mean_bHBO` / `mean_bHBR` | Float | Group mean contrast $\beta$. |
| `t_bHBO` / `t_bHBR` | Float | Group one-tailed *t*-statistic (`'right'` for HbO, `'left'` for HbR). |
| `p_value_bHBO` / `p_value_bHBR` | Float | Group *p*-value. |
| `test_result_bHBO` / `test_result_bHBR` | Binary (0/1) | Hypothesis test indicator (`1` = significant at $\alpha = 0.05$). |
| `hbo_hbr_test` | Binary (0/1) | `1` when both HbO increase and HbR decrease are significant. |

---

## 3. `data/results/6MBB_betas_GLM_by_ROI.xlsx`

ROI-level weighted linear regression results aggregating channel-level GLM contrasts (`Mother > Unfamiliar`) per hemisphere: Left (`L`), Right (`R`), and Bilateral (`A`).

* **Subject-level ROI sheets** (one sheet per ROI ID): include `ROI`, `ROIName`, `Hemisphere`, `Subj`, `BetaAverageHBO`, `pvalueHBO`, `VarChanHBO`, `tvalueHBO`, `BetaAverageHBR`, `pvalueHBR`, `tvalueHBR`, `HBOActived`, and `HBRActived`.
* **Group-level summary sheet (`All_ROI`):**

| Column | Type | Description |
| :--- | :--- | :--- |
| `ROI` | String | ROI numeric identifier with hemisphere suffix, e.g., `2 (R)`. |
| `ROIName` | String | Anatomical region name with hemisphere suffix, e.g., `SII (A)`. |
| `BetaAverageHBO` / `BetaAverageHBR` | Float | Group mean of subject-level weighted ROI $\beta$ estimates. |
| `pvalueHBO` / `pvalueHBR` | Float | One-tailed group *t*-test *p*-value (`'right'` for HbO, `'left'` for HbR). |
| `tvalueHBO` / `tvalueHBR` | Float | Group *t*-statistic (`NaN` for single-channel ROIs where channel variance is unavailable). |
| `HBOActived` / `HBRActived` | Binary (0/1) | Statistical significance flag ($p < 0.05$). |

---

## 4. `data/results/6MBB_HRV.xlsx`

Cardiac estimates derived from HbO signals (1.5–4.0 Hz bandpass) via Welch's power spectral density (*N* = 52 participants with valid trials in both conditions).

| Column | Type | Description |
| :--- | :--- | :--- |
| `subj` | Integer | Participant numeric ID. |
| `task` | String | Experimental condition (`"M"` = Mother, `"E"` = Unfamiliar Woman). |
| `hr_pwelch` | Float | Median heart rate (bpm) estimated from Welch PSD peaks. |
| `HRV` *(or `P95 - P5`)* | Float | Heart rate variability index operationalized as the 95th minus 5th percentile of HR (bpm). |

---

## 5. Auxiliary Mapping Tables (`scripts/helpers/`)

* **`channels_names.xlsx`:** Maps channel indices (`1–28`) to anatomical cortical labels (`BrainRegion`) and optode pairs.
* **`ROI.xlsx`:** Defines the channel-to-ROI mapping for Left Hemisphere (`LH`) and Right Hemisphere (`RH`) projections (allowing shared channels across adjacent ROIs):
  * **SI:** Channels 1–4 (LH), 15–18 (RH)
  * **SII:** Channels 5–6 (LH), 19–20 (RH)
  * **STS:** Channel 7 (LH), 21 (RH)
  * **STG:** Channel 8 (LH), 22 (RH)
  * **MTG:** Channels 7–11 (LH), 21–25 (RH)
  * **TPJ:** Channels 12 & 14 (LH), 26 & 28 (RH)
  * **pSTS:** Channels 10 & 13 (LH), 24 & 27 (RH)
* **`cw_nirs`**: raw .nirs files are converted to MATLAB class cw_nirs to be processed.

---

## 6. Synthetic data sample (`data/sample/`)

* **`sample_synthetic_001.lob / .nirs`:** Synthetic data sample simulating one subject.
