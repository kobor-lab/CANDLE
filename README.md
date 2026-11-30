# CANDLE

DNA methylation preprocessing and association analyses in placenta and cord blood from the CANDLE cohort.

## Repository Overview

This repository contains methods and R code for DNA methylation preprocessing, epigenome-wide association studies (EWAS), and gestational epigenetic clock analyses.

## 1. Preprocessing

DNA methylation quality control, normalization, probe filtering, and batch correction.

- [Preprocessing documentation](Preprocessing/)
- [View HTML preprocessing report](https://chainikonwar.github.io/CANDLE/Preprocessing/CANDLE_Preprocessing.html)

## 2. Association Analyses

### Epigenome-wide association studies (EWAS)

Robust linear regression analyses of 265,088 CpGs variable in both birth tissues, with multiple testing correction and biological effect size estimation.

- [EWAS methods and R code](Analysis/EWAS.md)

### Gestational epigenetic clocks

Estimation of epigenetic gestational age and gestational epigenetic age acceleration (gEAA) using the Haftorn, Knight, and Robust Placenta clocks.

- [Gestational clock methods and R code](Analysis/Gestational_Clocks.md)

