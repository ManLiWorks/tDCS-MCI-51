# tDCS-MCI

This repository contains trial-level behavioral data and analysis code for 51 participants in a within-participant study of cathodal high-definition transcranial direct current stimulation (HD-tDCS) and global conflict context. Participants completed cathodal and sham stimulation in mostly congruent (MC) and mostly incongruent (MI) contexts.

The main analysis uses diagnostic trials preceded by inducer trials (CG3, red/green → yellow/blue). The complementary analysis uses inducer trials preceded by diagnostic trials (CG2, yellow/blue → red/green).

## Analysis workflow

Start with `subject_data_all.xlsx`, which contains one row per formal task trial. It has 147,492 rows and consecutive participant IDs from 1 to 51.

| Step | Input | Code | Output |
| --- | --- | --- | --- |
| Prepare the analysis datasets | `subject_data_all.xlsx` | `loaddata.m` | `subject_data_proc.xlsx` and `subject_data_lmm.csv` |
| Run the raw RT and accuracy ANOVAs | `subject_data_proc.xlsx` | `procdata_anova.m` | `anova_RT_ACC.xlsx` |
| Run the log RT ANOVAs | `subject_data_proc.xlsx` | `procdata_logrt_anova.m` | `anova_logRT.xlsx` |
| Fit the log RT mixed models | `subject_data_lmm.csv` | `procdata_lmm.R` | `lmm_logRT.xlsx` |

Both MATLAB ANOVA scripts use `run_rm_anova.m`. The R script reads the contrast weights and optimizer starting values in `lmm_support/`.

### MATLAB

Open the repository folder in MATLAB. The workflow was tested with MATLAB R2022b and requires the Statistics and Machine Learning Toolbox.

```matlab
loaddata;
procdata_anova;
procdata_logrt_anova;
```

`loaddata.m` derives previous-trial conditions from the trial order within each block. Both RT and accuracy analyses require a correct response on the previous trial. RT additionally requires a correct response on the current trial and a finite RT above 200 ms. For accuracy, current omissions count as incorrect, and RTs of 200 ms or less are excluded. The workflow applies no additional three-standard-deviation trimming.

`subject_data_proc.xlsx` contains participant-level condition means and counts in `datares` and conflict effects in `datares_inte`. Raw RT is the arithmetic mean in milliseconds. Log RT is the mean of the natural log of each eligible trial RT in milliseconds. Each ANOVA workbook reports the 15 effects from the four-factor repeated-measures design and six conditional three-factor interactions for each outcome and transition direction.

### R

From the repository folder, run the following command with the `lme4`, `lmerTest`, and `writexl` packages installed. The workflow was tested with R 4.5.2, lme4 1.1-38, and lmerTest 3.1-3.

```sh
Rscript procdata_lmm.R
```

The script fits separate trial-level models for CG3 (63,751 trials) and CG2 (63,752 trials) using REML. The outcome is the natural log of trial RT in milliseconds.

```r
logRT ~ Stimulation * Context * Previous * Current +
    (1 + Stimulation + Context + Previous + Current | Subject)
```

`lmm_logRT.xlsx` reports Type III fixed-effect tests, conditional interactions, two-sided follow-up tests, and model diagnostics. Inference uses Satterthwaite denominator degrees of freedom and unadjusted p values.

## Trial-level data

The columns `sbjID`, `info_day`, `info_sessionNum`, and `info_trialNum` together identify a trial. In `subject_data_all.xlsx`, `rt` is in seconds, and blank `correct` and `rt` values indicate an omitted response. For `correct`, 1 indicates a correct response and 0 indicates an incorrect response.

| Column | Codes |
| --- | --- |
| `type_congCurrTrial` | 1 = congruent, 2 = incongruent |
| `type_context` | 1 = MC, 2 = MI |
| `type_tDCS` | 1 = cathodal HD-tDCS, 2 = sham |
| `sti_color` | 1 = red, 2 = green, 3 = blue, 4 = yellow |
| `sti_arrow`, `sti_correctAns`, `response` | 1 = upper left, 2 = lower right, 3 = lower left, 4 = upper right |

In `subject_data_lmm.csv`, `RT_ms` is in milliseconds, `CG` identifies the transition (2 = CG2, 3 = CG3), and `Previous` and `Current` use the same congruency codes.

See [Author contributions](AUTHOR_CONTRIBUTIONS.md) for contributor roles.
