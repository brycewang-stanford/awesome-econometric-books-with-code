* QuantEcon intro series, "Simple Linear Regression Model" (ch01.do).
clear all
do qel_setup.do
parity_open ch01

* 1.1 Ice-cream sales and temperature
input double(X Y)
32 2000
21 1000
24 1500
35 2500
10 500
11 900
22 1100
21 1500
27 1800
2 250
end
regress Y X
pex sec1_1
pnum sec1_1_formulas alpha_hat _b[_cons] beta_hat _b[X]

* 1.2 Life expectancy on log10 GDP per capita, 2018 (rows with any of the
* four columns missing dropped first, as the lecture's dropna)
import delimited using "$csv/life_expectancy.csv", clear asdouble case(preserve) stringcols(1 2)
drop if missing(cntry) | missing(year) | missing(life_expectancy) | missing(gdppc)
keep if year == 2018
gen double log_gdppc = log10(gdppc)
regress life_expectancy log_gdppc
pex sec1_2
pnum sec1_2_formulas alpha_hat _b[_cons] beta_hat _b[log_gdppc]

parity_close
