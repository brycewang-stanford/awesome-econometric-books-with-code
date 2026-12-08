* Hayashi, Econometrics, Chapter 5: panel estimators on the Summers-Heston data (ch05.do).
clear all
do hy_setup.do
parity_open ch05

import delimited using "$csv/pwt.csv", clear asdouble
xtset country_id year
gen double lny = ln(real_gdp_capita)
gen double lny_lag = L.lny
gen double growth = 100*(lny - lny_lag)
drop if missing(lny_lag)
forvalues y = 1962/1985 {
    gen double y`y' = (year == `y')
}

psum sec5_3_summ lny growth

regress lny lny_lag
pex sec5_3_pooled
xtreg lny lny_lag, fe
pex sec5_3_fe
estimates store fe
xtreg lny lny_lag, fe vce(cluster country_id)
pex sec5_3_fe_cl
xtreg lny lny_lag, re
pex sec5_3_re
estimates store re
regress D.lny D.lny_lag, noconstant
pex sec5_3_fd
xtreg lny lny_lag y1962-y1985, fe
pex sec5_3_fe_year
xtreg lny lny_lag y1962-y1985 if opec_member == "FALSE" & communist == "FALSE", fe
pex sec5_3_fe_sub
hausman fe re
psc sec5_3_hausman r(chi2)

parity_close
