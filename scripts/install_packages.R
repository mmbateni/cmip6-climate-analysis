packages <- c('extRemes','nortest')
missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) install.packages(missing,repos='https://cloud.r-project.org')
# Optional: install.packages('terra') for scripts/extract_netcdf.R.
