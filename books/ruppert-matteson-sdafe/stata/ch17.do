* Ruppert & Matteson, SDAFE 2e, Chapter 17 (ch17.do).
clear all
do sd_setup.do
parity_open ch17

import delimited using "$csv/capm2.csv", clear asdouble case(preserve)
gen double rf = Close_tbill/(100*253)
gen double EX_R_sp500 = Close_sp500/Close_sp500[_n-1] - 1 - rf
gen double EX_R_msft = Close_msft/Close_msft[_n-1] - 1 - rf
quietly regress EX_R_msft EX_R_sp500
pex ex17_1_msft
quietly regress EX_R_msft EX_R_sp500, noconstant
pex ex17_1_msft_noint

import delimited using "$csv/Stock_Bond_2004_to_2006.csv", clear asdouble case(preserve)
gen double riskfree = Three_month_treasury/365
gen double market = 100*(SP_AC/SP_AC[_n-1] - 1) - riskfree
foreach k in GM F UTX CAT MRK PFE IBM {
    gen double ex`k' = 100*(`k'_AC/`k'_AC[_n-1] - 1) - riskfree
    quietly regress ex`k' market
    pex ex17_2_`k'
}

parity_close
