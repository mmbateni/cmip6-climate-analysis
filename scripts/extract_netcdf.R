# Optional station-level extraction for regular Gregorian daily grids.
# Does not resolve nonstandard calendars; verify NetCDF metadata independently.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=3) stop('Usage: Rscript scripts/extract_netcdf.R manifest.csv station_coordinates.csv extracted_daily.csv')
if(!requireNamespace('terra',quietly=TRUE)) stop('Install terra first.')
manifest <- read.csv(args[1],stringsAsFactors=FALSE)
stations <- read.csv(args[2],stringsAsFactors=FALSE)
stopifnot(all(c('path','variable','station_set','model','scenario','unit') %in% names(manifest)),
          all(c('station','longitude','latitude') %in% names(stations)),!anyDuplicated(stations$station))
source('config/settings.R')
if(any(!is.finite(stations$longitude) | !is.finite(stations$latitude) | abs(stations$longitude)>180 | abs(stations$latitude)>90)) stop('Invalid WGS84 station coordinates.')
rows <- list()
for(i in seq_len(nrow(manifest))) {
  m <- manifest[i,];if(!m$station_set %in% c('kerman','idf')) stop('Unknown station_set.')
  expected <- if(m$station_set=='kerman') 'Kerman' else STATIONS
  st <- stations[match(expected,stations$station),];if(anyNA(st)) stop('Missing station coordinates.')
  r <- terra::rast(m$path,subds=m$variable)
  if(!nzchar(terra::crs(r))) stop('Missing raster CRS: ',m$path)
  dates <- terra::time(r)
  if(!inherits(dates,c('Date','POSIXt'))) stop('Unsupported raster time metadata: ',m$path)
  dates <- as.Date(dates)
  if(length(dates)!=terra::nlyr(r) || anyNA(dates) || anyDuplicated(dates) || any(diff(dates)!=1)) stop('Expected continuous Gregorian daily layers: ',m$path)
  p <- terra::vect(st,geom=c('longitude','latitude'),crs='EPSG:4326')
  p <- terra::project(p,terra::crs(r))
  values <- terra::extract(r,p,method='simple',ID=FALSE)
  if(ncol(values)!=length(dates) || anyNA(values)) stop('Missing or invalid extraction: ',m$path)
  for(j in seq_len(nrow(st))) {
    x <- as.numeric(unlist(values[j,],use.names=FALSE))
    x <- switch(m$unit,kg_m2_s=x*86400,mm_day=x,K=x-273.15,C=x,stop('Unsupported input unit.'))
    rows[[length(rows)+1L]] <- data.frame(station_set=m$station_set,station=st$station[j],model=m$model,scenario=m$scenario,date=dates,variable=m$variable,value=x)
  }
}
result <- do.call(rbind,rows)
if(anyDuplicated(result[c('station_set','station','model','scenario','date','variable')])) stop('Duplicate extracted daily values.')
write.csv(result,args[3],row.names=FALSE)
