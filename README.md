# CMIP6 climate projections and rainfall extremes in Iran

**R research workflows for two published studies** on precipitation and temperature distributions at Kerman and future intensity–duration–frequency (IDF) curves across Iran.

This repository is a reconstructed, all-R implementation of the published methods. It is not an archive of the original scripts or a verified reproduction of the published numerical results. The station observations and original model files are not included. The synthetic demonstration is for software checks only. All results are computed independently from inputs; no published numerical findings are used as calibration targets, expected test results, or acceptance criteria. Model selection and trend significance are determined by the data.

## Studies

| Workflow | Study 1 — Kerman | Study 2 — IDF curves |
| --- | --- | --- |
| Historical / future | 1965–2014 / 2051–2100 | 1965–2014 / 2051–2100 |
| Study area | Kerman synoptic station | 12 Iranian synoptic stations |
| Climate inputs | 3 CMIP6 models, Copernicus CDS | 5 NASA NEX-GDDP-CMIP6 models (0.25°) |
| Scenarios | SSP1-2.6, SSP2-4.5, SSP3-7.0, SSP5-8.5 | SSP1-2.6, SSP2-4.5, SSP3-7.0 |
| Methods | Monthly linear scaling, model evaluation, trend and distribution tests | Rank-based AMP scaling, pooled GEV, return levels and recurrence changes |

### Publications

1. Mianabadi, A., Bateni, M. M., & Mohammadi, S. (2023). Projection of changes in precipitation and temperature distributions using bias-corrected simulations of CMIP6 climate models (case study: Kerman synoptic station) [English translation of Persian title]. *Climate Change Research*, 4. [DOI: 10.30488/CCR.2023.399780.1139](https://doi.org/10.30488/CCR.2023.399780.1139).
2. Mianabadi, A., Bateni, M. M., & Babaei, M. (2024). Projection of future non-stationary intensity-duration-frequency curves using the pooled CMIP6 climate models. *Natural Hazards*, 120, 14311–14332. [DOI: 10.1007/s11069-024-06779-8](https://doi.org/10.1007/s11069-024-06779-8).

## Quick start

Install R (4.3 or later recommended). Open `climate-analysis.Rproj` in RStudio, or use a terminal in the repository root. Install the two required packages and run the deterministic synthetic demo:

```sh
Rscript scripts/install_packages.R
Rscript tests/test_methods.R
Rscript run_analysis.R demo
```

The demo generates synthetic daily records for Kerman and Zahedan, covering the complete time periods and model/scenario combinations. It writes results to `outputs/demo/`. A full run for all 12 stations uses real data and writes to `outputs/research/` instead. The included GitHub Actions workflow is configured to run method tests and the demo on pushes and pull requests. These checks have not yet been executed in the reconstruction environment (R was unavailable).

## Run the research analyses

1. Obtain authorized station observations and the required climate-model outputs. See [data instructions](data/README.md).
2. Prepare the two station-level daily CSVs in `data/raw/` using the specified schema. An optional NetCDF helper is supplied for regular gridded daily inputs.
3. Review `config/settings.R` and [methodological notes](docs/methods.md) and verify input provenance and analytical choices before interpreting results.
4. Run one or both analyses:

```sh
Rscript run_analysis.R kerman
Rscript run_analysis.R idf
Rscript run_analysis.R all
```

Inputs must contain complete daily Gregorian dates; the analysis rejects missing/duplicate records rather than silently interpolating them. Non-Gregorian model calendars require documented preprocessing before ingestion. Use the original station coordinates, model ensemble members and versions.

## Repository structure

```text
.
├── README.md
├── CITATION.bib
├── climate-analysis.Rproj
├── run_analysis.R
├── config/settings.R
├── R/
│   ├── common.R                 # Validation, metrics, MK, Sen, tests, graphics
│   ├── Persian_Paper.R                 # Study 1
│   └── NHaz.R                    # Study 2
├── scripts/
│   ├── install_packages.R
│   ├── generate_demo_data.R
│   └── extract_netcdf.R          # Optional nearest-cell station extraction
├── data/
│   ├── README.md
│   ├── stations_idf.csv          # Study station identifiers
│   └── raw/                     # Private inputs (gitignored)
├── docs/
│   ├── methods.md
│   └── release_checklist.md
├── tests/test_methods.R
└── .github/workflows/check.yml
```

## Independent validation

The tests check mathematical properties of KGE and RMSE, scaling, variance tests, duration-specific maxima and trends, model selection and GEV return-level inversion using synthetic inputs. They do not compare outputs to the articles. The Kerman model is selected separately for each variable by corrected historical paired-month KGE (ties: lower RMSE, then model name). The IDF distribution form is chosen from the calculated trend test. Percentage changes are not capped.

## Generated outputs

| Kerman | IDF |
| --- | --- |
| `monthly_bias_factors.csv` | `rank_bias_factors.csv` |
| `model_skill.csv` (daily/monthly r, RMSE, ME, KGE), `selected_models.csv` | `model_nrmse.csv` |
| `monthly_climatology.csv` | `observed_amp.csv`, `raw_amp.csv`, `corrected_pooled_amp.csv` |
| `annual_series.csv`, `seasonal_series.csv` | `mk_trends.csv` |
| `mann_kendall_sen.csv` | `gev_parameters.csv`, `gev_fits.rds`, `fit_failures.csv` |
| `normality_lilliefors.csv`, `distribution_tests.csv` | `idf_return_levels.csv`, `idf_annual_return_levels.csv` |
| `kernel_density.csv` | `intensity_changes.csv`, `historical_100yr_event_changes.csv` |
| Monthly/annual/density PNG figures | AMP boxplots, IDF and recurrence-change PNG figures |

Each run saves R/package versions and selected settings in `run_info.txt`. The plots illustrate the corresponding analyses but are not exact replicas of journal artwork. Station maps and the paper's original GIS projects are not reproduced; verified station coordinates and boundary/elevation datasets would be needed for that.

## Data availability, citation and licensing

Station observations are not redistributed here. Study 2 states that data are available on reasonable request. Climate-model data are available from their respective providers subject to their terms. Cite both relevant papers and the dataset providers when using these workflows. See `CITATION.bib` for BibTeX entries.

No software license is assigned by this reconstruction. Before public release, the repository owner should confirm rights to the code and choose a license (for example, MIT if appropriate). Do not commit copyrighted papers or station records without permission. The included `.gitignore` keeps raw inputs, generated data, outputs and common large climate files out of Git by default.
