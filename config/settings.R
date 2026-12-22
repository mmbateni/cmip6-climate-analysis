# Study design and explicit reconstruction choices.
HIST <- 1965:2014
FUT <- 2051:2100
SSP <- c('SSP1-2.6','SSP2-4.5','SSP3-7.0','SSP5-8.5')
KERMAN_MODELS <- c('ACCESS-CM2','MIROC6','MRI-ESM2-0')
# Select models from corrected historical scores, independently for each variable.
KERMAN_SELECTION_SCALE <- 'paired_months'
IDF_MODELS <- c('BCC-CSM2-MR','CNRM-CM6-1','CMCC-CM2-SR5','GFDL-ESM4','MRI-ESM2-0')
STATIONS <- c('Ahvaz','Bandarabbas','Bandaranzali','Gorgan','Kerman','Khoramabad',
              'Mashhad','Orumieh','Shiraz','Tehran','Yazd','Zahedan')
DURATIONS <- c(1L,2L,3L)
RETURN_PERIODS <- c(2,5,10,25,50,100)
ALPHA <- 0.05
# Calendar-year seasonal grouping: DJF = Jan, Feb, Dec of same year.
# Change to your original convention if it differs.
SEASON_LABELS <- c('DJF','MAM','JJA','SON')
# IDF trend screening: annual ensemble mean (50 chronological values).
# The paper does not specify ordering of pooled values in MK.
IDF_TREND_METHOD <- 'annual_mean' # alternative: 'pooled_cross_year'
# Single conditional curve at the midpoint; also export annual curves.
IDF_REFERENCE <- 'midpoint' # alternatives: 'first','last'
# Historical Kerman baseline is selected corrected models, not observations.
# Check against your original files; set 'observed' if needed.
KERMAN_BASELINE <- 'corrected'
