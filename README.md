# Evolving in the heat

This repository contains the data and R code for our paper *Evolving in the heat: Recent adaptation of vegetative and reproductive traits to climate change* (Romero-Bravo et al.).

We used a resurrection approach with ancestral and descendant seed accessions of *Hypericum perforatum* in two experiments:

- **Greenhouse common garden (2022):** seven ancestral–descendant pairs grown at 16, 20, 24 and 28 °C, with two growth rooms per temperature, at the Viikki Plant Growth Facilities (University of Helsinki).
- **Transplant experiment (2023):** the three pairs from Sussex (populations C3, C4 and C5) grown outdoors at Sussex (their local site), Meise, Helsinki and Oulu.

## Project structure

`data/raw/greenhouse/` raw data from the greenhouse experiment

`data/raw/transplant/` raw data from the transplant experiment

`data/clean/` cleaned datasets, created by scripts 01 and 06

`scripts/` analysis scripts, numbered in the order they run

`outputs/` figures, tables and saved selection gradients

`run_all.R` runs all scripts in the scripts directory in order

## How to run it

Open `Hypericum_evolving_in_the_heat.Rproj` in RStudio and run `run_all.R`. You can also run the scripts one by one, but keep the order, because some scripts use outputs from earlier ones. All paths are relative to the project folder, so nothing needs to be changed.

Every script starts by sourcing `00_setup.R`, which loads the packages, sets the paths and defines the figure themes. It also installs any missing packages (gsg comes from the CRAN archive). The R and package versions we used are listed in `outputs/sessionInfo.txt`.

The bootstrap of the selection gradients (scripts 09 and 10) takes several hours. The results are saved in `outputs/models/` and loaded automatically when they are there. To rerun the bootstrap, delete those files or set `rerun_gradients <- TRUE` in the scripts.

## Scripts

**Greenhouse experiment:**

- `01_gh_prepare_data.R` merges the plant measurements, flowering dates and flower sizes, and keeps the populations that have both temporal origins.
- `02_gh_trait_correlations.R` estimates partial correlations among traits (Fig. S3a).
- `03_gh_thermal_responses.R` runs the MANOVA, the mixed models of temperature and temporal origin, the post hoc comparisons and the reaction norms (Table 1, Tables S3–S6, Figs 2, S4 and S5).
- `04_gh_thermal_plasticity.R` calculates thermal plasticity for each accession and compares ancestors and descendants (Table S7, Fig. 3a).
- `05_gh_divergence.R` calculates temporal and among-population divergence, compares divergence with plasticity and estimates evolutionary rates in haldanes (Table S8, Figs 3 and S6).

**Transplant experiment:**

- `06_tr_prepare_data.R` merges the measurements from all sites with the flower sizes and calculates flowering day from sowing.
- `07_tr_trait_correlations.R` estimates partial correlations among traits (Fig. S3b).
- `08_tr_site_by_temporal_origin.R` runs the mixed models of temporal origin and site, the post hoc comparisons and the MANOVA (Table 2, Tables S9–S11, Fig. 4).
- `09_tr_selection_gradients.R` estimates selection gradients at Sussex and Helsinki and the optimum for flower number (Table 3, Fig. 5).
- `10_tr_selection_by_temporal_origin.R` estimates the same gradients separately for ancestral and descendant plants (Fig. S2).
- `11_tr_divergence_vs_selection.R` compares divergence with selection through angles, regressions and trait-level alignment (Table S12, Figs 6 and S7).

**Both experiments:**

- `12_greenhouse_vs_transplant.R` compares the correlation matrices from the greenhouse and the field, and the response to warming in the greenhouse with the direction of selection at Sussex (Table S13).

## Our approach

**Greenhouse.** We used variance-based metrics (Opedal et al. 2023), which express plasticity and divergence as proportional deviations from the grand mean, so they are comparable across traits and with each other:

- Thermal plasticity: variance of the log-transformed treatment means of each accession.
- Temporal divergence: variance of the log-transformed ancestral and descendant means of each population, averaged across treatments.
- Among-population divergence: population variance from mixed models of log-transformed traits, with 95% profile confidence intervals.
- Evolutionary rates in haldanes, using the pooled within-population standard deviation and assuming one generation per year.

**Transplant.** We used mean-standardised selection and divergence, so both are on the same proportional scale:

- Selection: generalised additive models (mgcv, REML) of capsule number on all traits, using all plants that flowered at each site, with traits and fitness divided by their site mean. Gradients and bootstrap standard errors (2000 bootstraps) come from `gsg::gam.gradients`. The random seed (2023, the year of the experiment) was fixed in advance so that the bootstrap results are reproducible. We could only estimate selection at Sussex and Helsinki, because too few plants flowered in Meise and capsules did not ripen in Oulu.
- Divergence: difference between descendant and ancestral means of the mean-standardised traits, for each population and site.

Flower area was square-root transformed before calculating any proportional metric, because of its dimensionality (Lande 1977). The mixed models, MANOVAs, correlations and Table S13 use the traits on their original scales.

## Raw data

In `data/raw/greenhouse/`:

- `Greenhouse_final_measurements.csv`: plant measurements.
- `Greenhouse_FlowPhen_DataCollection.csv`: flowering dates.
- `Greenhouse_doy_vs_date.csv`: lookup table to convert dates to day of the year.
- `Greenhouse_flower_measurements.csv`: flower diameter and area measured from photographs (up to three flowers per plant).

In `data/raw/transplant/`:

- `Transplant_merged_data.csv`: plant measurements and counts from all sites.
- `Transplant_diameter_area_by_flower.csv`: flower diameter and area measured from photographs.

## Licence

This repository (data and code) is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
