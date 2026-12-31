# Urban Climate-Health Resilience
This repository contains the R code needed to run the Urban Climate Health Resilience modelling workflow and reproduce the final outputs used for the manuscript in-text estimates and exhibits. Please note that the underlying data are not shared in the public version of this repository. They are available from the authors upon reasonable request.

## How to run the model
1. Sync the full shared folder to your local computer, or copy the full folder to a local directory.
2. Open the R project file: urban_climate_health_resilience.Rproj.
3. Open the main workflow script 02_codes/00_full_run.R and run from start to finish.

## Outputs
Running the model will overwrite files in 01_data/02_interim, 01_data/03_final, and 03_exhibits.
The outputs needed for the manuscript in-text numbers and exhibits are saved in 03_exhibits.

## Runtime and disk requirements
The full workflow takes approximately 7 to 24 days to run on a desktop PC, depending on computing power. Saving the raw data to files requires approximately 105GB of available disk space; running the model generates another 41GB in data.
