* Stock and Watson 4e, Chapter 2 -- Stata reference run of the authors'
* ch2_4e_cps_earnings_box.do and ch2_4e_djia_box.do (graphs left out).
clear all
do sw_setup.do
parity_open ch02

use "$sw/cps_ch2.dta", clear
psum sec2_1_all ahe
summarize ahe, detail
pnum sec2_1_all_pct p90 r(p90)
foreach s in 2 1 {
    foreach e in 39 43 {
        preserve
        keep if a_sex == `s' & a_hga == `e'
        psum sec2_1_sex`s'_edu`e' ahe
        restore
    }
}

use "$sw/djia_daily.dta", clear
tsset date
sort date
gen dpctchg = 100*(djia[_n]-djia[_n-1])/djia[_n-1]
su dpctchg if tin(01jan1980,29sep2017)
pnum sec2_2_moments mean r(mean) var r(Var) N r(N)
sca mm = r(mean)
sca ss = sqrt(r(Var))
gen dpctchg_std = (dpctchg-mm)/ss
gen pnorm = 2*normal(-abs(dpctchg_std))
sort pnorm
forvalues i = 1/10 {
    pnum sec2_2_extreme`i' date date[`i'] chg dpctchg[`i'] std dpctchg_std[`i'] p pnorm[`i']
}

parity_close
