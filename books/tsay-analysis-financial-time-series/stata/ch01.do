* Tsay, Analysis of Financial Time Series, 3rd ed., Chapter 1 (ch01.do).
* Run python af_data.py first (CSV copies of the data).
clear all
do af_setup.do
parity_open ch01

capture program drop pctret
program define pctret
    * pctret <var> <name>: <name>_s = 100 r, <name>_l = 100 ln(1 + r)
    args v n
    gen double `n'_s = 100 * `v'
    gen double `n'_l = 100 * ln(1 + `v')
end

* Table 1.2, daily
import delimited using "$csv/d-ibm3dx7008.csv", clear asdouble
pctret sprtrn sp
pctret vwretd vw
pctret ewretd ew
pctret rtn ibm
psumd sec1_2_daily_index sp_s sp_l vw_s vw_l ew_s ew_l ibm_s ibm_l
ttest ibm_l == 0
pnum sec1_2_ttest mean r(mu_1) se r(se) t r(t) p r(p)

foreach s in intc:d-intc7208 mmm:d-3m7008 msft:d-msft8608 c:d-c8608 {
    gettoken k f : s, parse(":")
    local f = substr("`f'", 2, .)
    import delimited using "$csv/`f'.csv", clear asdouble
    pctret rtn `k'
    psumd sec1_2_daily_`k' `k'_s `k'_l
}

* Table 1.2, monthly
import delimited using "$csv/m-ibm3dx2608.csv", clear asdouble
pctret sprtn sp
pctret vwrtn vw
pctret ewrtn ew
pctret ibmrtn ibm
psumd sec1_2_monthly_index sp_s sp_l vw_s vw_l ew_s ew_l ibm_s ibm_l

foreach s in intc:m-intc7308 mmm:m-3m4608 msft:m-msft8608 c:m-c8608 {
    gettoken k f : s, parse(":")
    local f = substr("`f'", 2, .)
    import delimited using "$csv/`f'.csv", clear asdouble
    pctret rtn `k'
    psumd sec1_2_monthly_`k' `k'_s `k'_l
}

parity_close
