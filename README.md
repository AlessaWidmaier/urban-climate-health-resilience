# Urban Climate-Health Resilience
This repository contains the R code and outputs accompanying the manuscript "Urban Climate-Health Resilience: An Integrative Spatiotemporal Model to Project Climate-Attributable Health Risks and Quantify the Benefits of Locally Tailored Interventions".

The modelling workflow estimates the health burden attributable to air pollution and heat across more than 11,000 cities worldwide, projects future burdens under two climate and socioeconomic scenarios, and evaluates the potential health benefits of four urban interventions.

## Repository structure
- 02_codes contains all R scripts required to reproduce the analysis.
- 03_exhibits contains the figures, tables and numerical estimates underpinning the manuscript and supplementary information.

## Data availability
The underlying datasets are excluded from this repository due to their size and third-party data-sharing restrictions. Data and instructions for accessing the underlying sources are available from the authors upon reasonable request, subject to applicable licensing restrictions.

## Software requirements
The analysis is implemented in R. The main workflow script automatically installs missing R packages and loads the required dependencies.

## How to run the model
1. Download or clone this repository to a local directory.
2. Obtain the underlying input data from the authors and place them in 01_data/01_raw, preserving the supplied folder structure.
3. Open a new R session and set the working directory to the root of the repository.
4. Run 02_codes/00_full_run.R from start to finish.
The default configuration runs both climate scenarios (SSP2-4.5 and SSP3-7.0) sequentially, using 500 paired Monte Carlo draws per scenario. Model parameters and scenario settings are specified in Section 2 of the main workflow script.

All required intermediate and final output directories are created automatically.

## Outputs
Running the full workflow generates or overwrites files in the following directories:
- 01_data/02_interim – intermediate datasets and model checkpoints.
- 01_data/03_final – final model estimates.
- 03_exhibits – manuscript figures, tables and numerical estimates.
The file 03_exhibits/paper_numbers.csv contains key numerical estimates reported in the manuscript.

## Runtime and disk requirements
A full model run covering both scenarios takes approximately 7–24 days on a desktop computer, depending on hardware specifications.

The raw input data occupy approximately 105 GB, with intermediate and final outputs requiring a further 41 GB. At least 200 GB of available disk space is recommended to accommodate temporary files generated during processing.
