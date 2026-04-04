# Differential Gene Expression (DGE) Pipeline: ER+ vs ER- Breast Cancer

## Overview
This repository contains a complete, scratch-built Python pipeline for analyzing bulk RNA-seq clinical data. It mathematically isolates the genetic biomarkers driving Estrogen Receptor-Positive (ER+) breast cancer compared to ER- cohorts using the METABRIC dataset.

## The Architecture
1. **Data Wrangling:** Uses `pandas` to segment 1,900+ patients into clinical cohorts and coerce noisy clinical matrices into pure, math-ready dataframes.
2. **Statistical Engine:** Loops through genomic data using `scipy.stats` to calculate Log2 Fold Change and execute independent Welch's T-tests.
3. **FDR Correction:** Applies the Benjamini-Hochberg False Discovery Rate (`statsmodels`) to aggressively penalize P-values and eliminate false positives caused by the multiple testing problem.
4. **Visualization:** Utilizes `seaborn` and `matplotlib` to dynamically generate a biologically thresholded Volcano Plot.

## Biological Results
The pipeline successfully identified major ER+ pathway drivers, specifically highlighting the massive upregulation of **GATA3**, **BCL2**, and **MAPT**, which aligns perfectly with current clinical oncology literature.

## Visual Output
<img width="1000" height="616" alt="DGE_analysis" src="https://github.com/user-attachments/assets/493f0530-0849-4368-92c2-c94f76816c11" />
