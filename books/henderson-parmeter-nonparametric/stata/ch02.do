* Henderson and Parmeter, Chapter 2 -- Stata reference run for ch02_density_univariate.py
* (the bandwidths come from <cache>/derived/ch02_bw.csv, written by the script)
clear all
do anp_setup.do
parity_open ch02

import delimited using "$der/ch02_bw.csv", clear asdouble stringcols(2 3)
forvalues i = 1/`=_N' {
    local h_`=year[`i']'_`=kernel[`i']'_`=rule[`i']' = h[`i']
}

hpdata
gen double yy = y / l
bymean yy
keep year yy
tempfile hp
save `hp'

local k_ep epan2
local k_bi biweight
local k_gau gaussian
foreach yr in 1960 1975 1990 2005 {
    use `hp', clear
    keep if year == `yr'
    sort yy
    * 2.2 rule of thumb, three kernels
    foreach s in ep bi gau {
        kdensity yy, kernel(`k_`s'') bwidth(`h_`yr'_`s'_rot') at(yy) generate(f) nograph
        pvec sec2_2_rot_`s'_`yr' f
        drop f
    }
    * 2.3 likelihood and least-squares cross-validation, plug-in
    foreach s in ep gau {
        foreach rule in lcv lscv {
            kdensity yy, kernel(`k_`s'') bwidth(`h_`yr'_`s'_`rule'') at(yy) generate(f) nograph
            pvec sec2_3_`rule'_`s'_`yr' f
            drop f
        }
    }
    kdensity yy, kernel(gaussian) bwidth(`h_`yr'_gau_dpi') at(yy) generate(f) nograph
    pvec sec2_3_dpi_gau_`yr' f
    drop f
}

parity_close
