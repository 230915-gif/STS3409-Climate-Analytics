
# STS3409 – Timor Leste Climate Analytics

## Project Overview

This project focuses on statistical modelling and analysis of daily climate data in Timor-Leste. The study applies Maximum Likelihood Estimation (MLE) to estimate the parameters of different probability distributions and evaluate their suitability for modelling climate variables.

An interactive R Shiny dashboard is also developed to explore the dataset and present the statistical analysis.

## Objectives

1. To analyse daily temperature, rainfall and evaporation data in Timor-Leste.
2. To estimate distribution parameters using Maximum Likelihood Estimation (MLE).
3. To examine the suitability of Normal, Gamma and Weibull distributions.
4. To evaluate model uncertainty using confidence intervals and statistical diagnostics.
5. To develop an interactive Shiny dashboard for climate data exploration.

## Dataset Description

- **Location:** Timor-Leste
- **Study Period:** 1974–2014
- **Total Observations:** 14,974 daily records
- **Variables:** Temperature, Rainfall and Evaporation

## Statistical Methods

- Maximum Likelihood Estimation (MLE)
- Normal, Gamma and Weibull distributions
- BFGS numerical optimisation
- Observed Fisher Information
- Delta Method and Wald Confidence Intervals
- Profile Likelihood Confidence Intervals
- Model diagnostics and distribution comparison

## Repository Contents

| File | Description |
|---|---|
| `app1.R` | R Shiny dashboard source code |
| `timor_leste_clean.csv` | Cleaned daily climate dataset |
| `SCL_1_STS3409.pdf` | Final report |
| `README.md` | Project documentation |
| `Presentation Slide Timor Leste.pdf` | Presentation Slide |

## Software and Packages

This project uses R and the following packages:

- shiny
- ggplot2
- dplyr
- DT

## Project Links

The following links provide access to the project presentation, interactive dashboard and source code repository.

- **Canva Presentation:** [View STS3409 Assignment 1 Slides](https://canva.link/79op4m4e7c2eev1)
- **Shiny Dashboard:** [Access STS3409 Climate Dashboard](https://ainaadyriana.shinyapps.io/STS3409_Shiny_Dashboard/)
- **GitHub Repository:** [STS3409 Assignment 1](PASTE-YOUR-ASSIGNMENT-1-GITHUB-LINK-HERE)

## Course Information

**Course:** STS3409 – Computational Statistics  
**Project:** SCL 1  
**Institution:** Universiti Putra Malaysia (UPM)

## Group Members

- Nurin Imani Binti Nasir (222398)
- Muhammad Iman Fahmi Bin Zulkifli (230686)
- Aina Adyriana Binti Abu Bakar (230915)

**Lecturer:** Dr Ahmad Hakiim bin Jamaluddin
