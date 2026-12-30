# Big Health Data Final Group Project

## Project Overview

This project analyzes country-level data from 2012 to 2021 to investigate the relationships between suicide rates, life evaluation, economic conditions, income inequality, and unemployment.

The project integrates data from multiple international sources, including the Human Development Reports (HDR), World Health Organization (WHO), and World Bank World Development Indicators (WDI).

## Research Questions

### Q1. [Insert your Q1 research question]

[Describe the analysis and its main objective.]

### Q2. [Insert your Q2 research question]

[Describe the analysis and its main objective.]

### Q3. [Insert your Q3 research question]

[Describe the analysis and its main objective.]

### Q4. [Insert your Q4 research question]

[Describe the analysis and its main objective.]

## Data Sources

- **Human Development Reports (HDR):** https://hdr.undp.org/
- **World Health Organization (WHO):** https://www.who.int/
- **World Bank World Development Indicators (WDI):** https://databank.worldbank.org/source/world-development-indicators

## Project Structure

```text
Final_Report/
├── README.md
├── .gitignore
├── merged_hdr_who_whr_wdi_2012_2021.csv
├── Q1.R
├── Q2.R
├── Q3.R
├── Q4.R
└── output/
```

## Requirements

- R version 4.3.0 or later
- Required R packages:

```r
install.packages(c(
  "tidyverse",
  "dplyr",
  "ggplot2",
  "rpart",
  "rpart.plot",
  "pROC"
))
```

## How to Run

1. Clone or download this repository.
2. Open the project folder in RStudio.
3. Set the project folder as the working directory.
4. Make sure the integrated dataset is located in the project root directory.
5. Run the corresponding R scripts (Q1.R–Q4.R).

## Reproducibility

All analyses use the integrated dataset:

`merged_hdr_who_whr_wdi_2012_2021.csv`

The dataset contains country-level observations from 2012 to 2021. The R scripts are designed to use this shared dataset as their common input.

## Notes

This project was developed for academic and educational purposes.
