# Input data

## Sources and provenance

- Study 1: [Copernicus Climate Data Store](https://cds.climate.copernicus.eu/) CMIP6 daily data and Kerman station observations. Models: ACCESS-CM2, MIROC6, MRI-ESM2-0.
- Study 2: [NASA NEX-GDDP-CMIP6](https://www.nccs.nasa.gov/services/data-collections/land-based-products/nex-gddp-cmip6), downscaled daily precipitation at 0.25°, plus observations at the 12 stations in `stations_idf.csv`. Models: BCC-CSM2-MR, CNRM-CM6-1, CMCC-CM2-SR5, GFDL-ESM4, MRI-ESM2-0.
- Original data are not provided in the papers as machine-readable daily records. Contact the authors or appropriate data custodians. Record dataset version, ensemble member, source URLs, calendar, native units, station coordinates and preprocessing choices in a private provenance file.

## Required input files

`data/raw/kerman_daily.csv`

```csv
station,model,scenario,date,pr_mm,tas_c
Kerman,OBS,historical,1965-01-01,0.0,4.2
Kerman,ACCESS-CM2,historical,1965-01-01,0.2,4.8
Kerman,ACCESS-CM2,SSP1-2.6,2051-01-01,0.1,6.0
```

`data/raw/idf_daily.csv`

```csv
station,model,scenario,date,pr_mm
Kerman,OBS,historical,1965-01-01,0.0
Kerman,BCC-CSM2-MR,historical,1965-01-01,0.1
Kerman,BCC-CSM2-MR,SSP1-2.6,2051-01-01,0.0
```

Examples above are fabricated schema illustrations, not research observations. Each file must contain one row per station/model/scenario/date, complete daily records from 1965-01-01 to 2014-12-31 for `historical`, and 2051-01-01 to 2100-12-31 for each required SSP. Observations have `model=OBS` and only the historical scenario. Use exact identifiers from `config/settings.R`; the two studies have separate files because their CMIP6 products and model sets differ.

| Field | Meaning |
| --- | --- |
| station | Study station name, exact capitalization |
| model | CMIP6 model name, or OBS |
| scenario | historical, SSP1-2.6, SSP2-4.5, SSP3-7.0, or (Kerman only) SSP5-8.5 |
| date | Gregorian ISO date (YYYY-MM-DD) |
| pr_mm | Daily precipitation amount in mm (nonnegative) |
| tas_c | Daily mean temperature in degrees Celsius (Kerman only) |

If the observed data contain only minimum and maximum temperature, calculate `tas_c = (tasmin_c + tasmax_c)/2` if that matches the original analysis. Do not use this as a replacement for a provided mean-temperature variable without recording the choice. For precipitation flux in kg m^-2 s^-1, multiply by 86400 to obtain daily mm; temperature in Kelvin converts by subtracting 273.15. Check native units, temporal aggregation, calendar and missing-value flags first. Do not label 360-day data as Gregorian dates. This repo intentionally fails on incomplete calendars; the original calendar treatment must be resolved before analysis.

## Optional extraction from NetCDF

Install `terra` with `install.packages('terra')`. Prepare a manifest with columns `path,variable,station_set,model,scenario,unit` where `variable` is a NetCDF subdataset name (e.g. pr or tas), `station_set` is `kerman` or `idf`, and `unit` is one of `kg_m2_s`, `mm_day`, `K`, `C`. Use a separate row for each file/variable; multiple years/files can be concatenated. Prepare a station CSV with `station,longitude,latitude`, using original station coordinates, not city-center proxies. No coordinates are fabricated here. The helper extracts nearest regular-grid cells using terra. It writes intermediate long-format CSVs; combine with the quality-controlled observations and reshape `pr`/`tas` to the required input format. It does not download data or resolve nonstandard calendars. Inspect output carefully before use.

```sh
Rscript scripts/extract_netcdf.R manifest.csv station_coordinates.csv extracted_daily.csv
```

## Synthetic demo

`Rscript run_analysis.R demo` generates an explicitly labeled synthetic dataset under `data/demo/` and does not touch `data/raw/`. Generated data and plots are excluded from Git. Never cite synthetic values as results of the publications.
