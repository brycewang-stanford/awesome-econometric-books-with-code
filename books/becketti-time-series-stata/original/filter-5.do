capture log close
log using filter-5, replace
use ${ITSUS_DATA}/quarterly, clear
//tssmooth hwinters hw = gdp
