# Late frosts constrain sugar maple regeneration at its northern range limit, while light mitigates harsh climatic conditions
 
This repository contains the R code and data to retrieve the results and graphs from the "doi here" study. We aimed to determine whether temperature and frost events limit the regeneration of sugar maple (*Acer saccharum* Marshall) seedlings, an emblematic temperate tree species, beyond its northern range limit using a transplantation experiment.
 
## Citation
 
Soubeyrand M., Beekharry A., Brice M-H., Gennaretti F., Grondin P., Bergeron Y. (2027). Late frosts constrain sugar maple regeneration at its northern range limit, while light mitigates harsh climatic conditions. Submitted in Journal of Vegetation Science
 
Please cite this article for any work that re-uses this code.
 
## Data availability
 
Data are available in the `data` folder of this repository.
 
## Repository structure
 
```
.
├── code/
│   ├── climate_figure2_figS1.R           # climate variables, Figure 2, Figure S1
│   ├── germination_models.R              # germination models, Figures 3-4, SI
│   ├── height_growth_models.R            # height growth models, Figures 6-7, SI
│   ├── mortality_frost_injury_models.R   # mortality and frost injury, Figure 5, SI
│   ├── study_area_map.R                  # study area map
│   ├── long_term_temperature_plot.R      # 1980-2018 temperature plot
│   └── diagnostic_plot_function.R        # diagnostic_plots(), sourced by the model scripts
├── data/                                 # input data
└── figures/                              # figures written by the scripts
```
 
All paths are relative to the project root (found with the `here` package), so the scripts can be run from any working directory once the repository is cloned.
 
## Workflow
 
Run `climate_figure2_figS1.R` first: it creates the climate files (`clim_germination.rds` and `clim_growth.rds`) read by the three model scripts. The map and the long-term temperature plot are independent. `diagnostic_plot_function.R` is sourced by the model scripts and does not need to be run.
 
| Script | What it does | Main outputs |
|--------|--------------|--------------|
| `climate_figure2_figS1.R` | Gap-fills observed temperature with bias-corrected ERA5 data, counts late frost events, computes seasonal temperature and precipitation | `data/clim_germination.rds`, `data/clim_growth.rds`, Figure 2, Figure S1 |
| `germination_models.R` | Germination models (binomial GLMM) and model selection | Figures 3 and 4, SI figures |
| `height_growth_models.R` | Height growth models (linear mixed model) and model selection | Figures 6 and 7, SI figure |
| `mortality_frost_injury_models.R` | Mortality and frost injury models (binomial GLMM) and model selection | Figure 5, SI figure |
| `study_area_map.R` | Map of the study sites and bioclimatic domains | `figures/map.png`, `figures/map.pdf` |
| `long_term_temperature_plot.R` | Mean temperature 1980-2018 and experimental period | `figures/Temperature_1980-2018.png` |
 
## Input data
 
| File or folder (in `data/`) | Used by | Description |
|-----------------------------|---------|-------------|
| `germination.xlsx` | germination_models.R | Germination counts (out of 100 seeds per plot) |
| `height.xlsx` | height_growth_models.R, mortality_frost_injury_models.R | Seedling heights 2005-2007 (codes: `c` = cold injury, `d`/`m` = dead) |
| `temperature.rds` | climate_figure2_figS1.R | Observed temperature from field loggers |
| `temperature_era5.csv` | climate_figure2_figS1.R | ERA5 hourly temperature (K) |
| `precipitation_era5.csv` | climate_figure2_figS1.R | ERA5 hourly precipitation (m) |
| `monthly_climate_1980-2018.csv` | long_term_temperature_plot.R | Monthly mean temperature, 1980-2018 |
| `dom_bio/` | study_area_map.R | Shapefile of the Quebec bioclimatic domains (`dom_bio.shp`) |
| `quebec/` | study_area_map.R | Shapefile of the Quebec boundary (`quebec.shp`) |
| `limite_ERS/` | study_area_map.R | Shapefile of the northern limit of the sugar maple range (`ERS_northern_boundary.shp`) |
| `clim_germination.rds`, `clim_growth.rds` | germination_models.R, height_growth_models.R, mortality_frost_injury_models.R | Seasonal climate variables, **generated** by `climate_figure2_figS1.R` |
 
## R packages required
 
* The [tidyverse](https://www.tidyverse.org/) packages (dplyr, tidyr, readr, lubridate, ggplot2, ...);
* the here package to build file paths relative to the project;
* the sf, maps and ggspatial packages to manipulate and display spatial objects;
* the readxl package to read excel files;
* the lme4, lmerTest, car, AICcmodavg and MuMIn packages to model germination, height growth and mortality, and to select models;
* the ggeffects, DHARMa and binom packages for model predictions, diagnostics and confidence intervals;
* the ggpubr and cowplot packages working with the ggplot2 package to display results.
