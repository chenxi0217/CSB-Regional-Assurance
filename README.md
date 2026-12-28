# Optimizing Regional Sample Size Allocation in MRCTs Using Conformal Selective Borrowing

## Overview

This repository contains the R code for the simulation studies accompanying the manuscript:

**Optimizing Regional Sample Size Allocation in Multi-Regional Clinical Trials Using Selective Borrowing**

This project develops a conformal selective borrowing (CSB) framework for optimizing regional sample size allocation in multi-regional clinical trials (MRCTs). The proposed framework integrates region-specific treatment effect estimation with regional consistency assurance to investigate how information borrowing can strengthen regional evidence under limited regional enrollment and population heterogeneity.

By combining conformal prediction with covariate-adjusted treatment effect estimation, CSB adaptively incorporates compatible information from the rest-of-world (RoW) population while mitigating potential bias arising from covariate shift and outcome drift.

## Methods

The simulation studies compare four approaches to region-specific treatment effect estimation:

- **No Borrowing (NB):** Covariate-adjusted estimation using only subjects enrolled in the target region.
- **Naive Full Borrowing (FB-naive):** Estimation by directly pooling observations across regions.
- **Full Borrowing (FB):** Covariate-adjusted estimation incorporating all available RoW observations.
- **Conformal Selective Borrowing (CSB):** Covariate-adjusted estimation incorporating selected RoW observations based on arm-specific conformal compatibility assessment and adaptive threshold selection.

The proposed framework evaluates both treatment effect estimation performance and Method 1 regional consistency assurance to inform regional sample size allocation.

## Simulation Design

The simulation studies investigate the performance of the competing methods across different trial designs and patterns of regional heterogeneity, including:

- Total trial sample size.
- Target-region enrollment proportion.
- Covariate shift between regional populations.
- Regional treatment effect heterogeneity.
- Outcome drift among incompatible RoW subjects.
- Proportion of incompatible RoW subjects.
- Arm-specific patterns of outcome incompatibility.
- Regional consistency thresholds.

Both unconditional and conditional Method 1 regional consistency assurance are evaluated. Conditional assurance is assessed given successful demonstration of overall trial efficacy.

## Performance Measures

### Region-Specific Treatment Effect Estimation

- Bias
- Empirical standard deviation
- Mean squared error (MSE)
- Relative MSE
- Estimated standard error
- Confidence interval width
- Confidence interval coverage

### Regional Consistency Assurance

- Unconditional Method 1 assurance
- Conditional Method 1 assurance
- Overall trial power

These measures are jointly evaluated to investigate the potential of selective borrowing to reduce regional sample size requirements while maintaining satisfactory estimation performance.

## Repository Contents

| File | Description |
|------|-------------|
| `csb_method1_assurance_simulation_code.R` | Main simulation script for treatment effect estimation, adaptive borrowing, regional consistency assurance, and sample size allocation. |

## Software Requirements

The simulation code is implemented in R and requires the following packages:

- `dplyr`
- `purrr`
- `tibble`
- `tidyr`
- `MASS`
- `quantreg`
- `parallel`
- `tictoc`

The required packages can be installed using:

```r
install.packages(c(
  "dplyr",
  "purrr",
  "tibble",
  "tidyr",
  "MASS",
  "quantreg",
  "tictoc"
))
```

The `parallel` package is included with the standard R installation.

## Running the Simulations

The main simulation script contains configurable parameters for:

- Number of simulation replications.
- Number of bootstrap replications.
- Number of bootstrap replications for adaptive threshold selection.
- Total sample sizes and regional enrollment proportions.
- Regional heterogeneity scenarios.
- Number of parallel computing cores.
- Output directory.

Before running the script, modify the simulation settings and output paths according to the desired configuration and computing environment.

The simulations can be executed from an R session using:

```r
source("csb_method1_assurance_simulation_code.R")
```

Alternatively, the script can be executed from the command line:

```bash
Rscript csb_method1_assurance_simulation_code.R
```

Due to the computational cost of repeated bootstrap estimation and adaptive borrowing, parallel computing is recommended for large-scale simulation studies. Users may initially reduce the number of simulation and bootstrap replications to verify the configuration before conducting full-scale experiments.

## Reproducibility

The simulation code includes random seed specifications, configurable scenario settings, and automated result summaries to facilitate reproducibility.

Simulation results are saved in RDS and CSV formats for subsequent analysis and visualization.

The simulation studies use synthetically generated data and do not require access to individual-level clinical trial data.

## Citation

If you use the methodology or code in this repository, please cite the accompanying manuscript:

> Optimizing Regional Sample Size Allocation in Multi-Regional Clinical Trials Using Selective Borrowing. 
Full bibliographic information will be provided upon publication.

## Contact

For questions regarding the methodology or implementation, please contact:

**Chenxi Li**  
Department of Biostatistics and Bioinformatics  
Duke University
