* Cameron, Analysis of Economics Data (2022)
* Chapter 17 -- panel data, time series data, causation (aed_ch17.do).
clear all
do aed_setup.do
parity_open ch17

* --- 17.3 NBA (Table 17.1)
use "$dd/AED_NBA.DTA", clear
local V revenue lnrevenue wins season playoff champ allstars lncitypop teamid
psumm sec17_3_summ `V'
xtset teamid
foreach v of local V {
    pxtsum sec17_3_xtsum_`v' `v'
}
bysort teamid: egen double meanlnrev = mean(lnrevenue)
bysort teamid: gen obsnum = _n
psumm sec17_3_between meanlnrev if obsnum == 1
generate double mdifflnrev = lnrevenue - meanlnrev
psumm sec17_3_within lnrevenue mdifflnrev
regress lnrevenue wins
pex sec17_3_ols_wins
correlate revenue lnrevenue wins season playoff champ allstars lncitypop
matrix C = r(C)
forvalues i = 2/8 {
    forvalues j = 1/`=`i'-1' {
        pnum sec17_3_corr r`i'_`j' C[`i',`j']
    }
}

* --- Table 17.2: pooled OLS
xtset teamid season
regress lnrevenue wins season
pex sec17_3_olsdef
regress lnrevenue wins season, vce(robust)
pex sec17_3_olshet
regress lnrevenue wins season, vce(cluster teamid)
pex sec17_3_olsclu

* --- Table 17.3: pooled, RE, FE
local X wins season playoff champ allstars lncitypop
regress lnrevenue `X', vce(robust)
pex sec17_3_long_het
regress lnrevenue `X', vce(cluster teamid)
pex sec17_3_long_clu
xtreg lnrevenue `X', re
pex sec17_3_redef
pnum sec17_3_redef_info sigma_u e(sigma_u) sigma_e e(sigma_e) frac_u e(rho)
xtreg lnrevenue `X', re vce(robust)
pex sec17_3_rerob
xtreg lnrevenue `X', fe
pex sec17_3_fedef
xtreg lnrevenue `X', fe vce(robust)
pex sec17_3_feclu

* --- 17.6 logit and LPM
use "$dd/AED_EARNINGS_COMPLETE.DTA", clear
generate dbigearn = earnings > 60000
psumm sec17_6_summ dbigearn
logit dbigearn age education, vce(robust)
pex sec17_6_logit
margins, dydx(*)
pmg sec17_6_margins
regress dbigearn age education, vce(robust)
pex sec17_6_lpm

* --- 17.5 interest rates (tsset by time)
capture program drop pbg
program define pbg
    args id
    quietly estat bgodfrey, lags(12)
    tempname C P D
    matrix `C' = r(chi2)
    matrix `P' = r(p)
    matrix `D' = r(df)
    file write pfile "`id',stat," %21.0g (`C'[1,1]) ",0" _n
    file write pfile "`id',df," %21.0g (`D'[1,1]) ",0" _n
    file write pfile "`id',p," %21.0g (`P'[1,1]) ",0" _n
end
capture program drop rcg
program define rcg
    * rcg <id>: corrgram (40 lags) of the residuals of the last regression
    args id
    tempvar u
    quietly predict double `u' if e(sample), resid
    pcorrgram `id' `u' 40
end

use "$dd/AED_INTERESTRATES.DTA", clear
tsset time
psumm sec17_5_summ gs10 gs1 dgs10 dgs1
regress gs10 gs1 time
pex sec17_5_levels
rcg sec17_5_levels_cg
newey gs10 gs1 time, lag(24)
pex sec17_5_levels_newey
pcorrgram sec17_5_cg_gs10 gs10 40
pcorrgram sec17_5_cg_gs1 gs1 40
regress gs10 time
pex sec17_5_gs10_trend
rcg sec17_5_gs10_trend_cg
regress gs1 time
pex sec17_5_gs1_trend

regress gs10 l.gs10
pex sec17_5_ar1_gs10
rcg sec17_5_ar1_gs10_cg
pbg sec17_5_ar1_gs10_bg
regress gs1 l.gs1
pex sec17_5_ar1_gs1
rcg sec17_5_ar1_gs1_cg
pbg sec17_5_ar1_gs1_bg

pcorrgram sec17_5_cg_dgs10 dgs10 40
pcorrgram sec17_5_cg_dgs1 dgs1 40
regress gs10 gs1 time
pex sec17_5_levels2
regress dgs10 dgs1
pex sec17_5_changes
rcg sec17_5_changes_cg

newey dgs10 dgs1 l.dgs1 l2.dgs1, lag(3)
pex sec17_5_dl_newey
regress dgs10 dgs1 l.dgs1 l2.dgs1
pex sec17_5_dl
pfit sec17_5_dl_fit
regress dgs10 l.dgs10 l2.dgs10
pex sec17_5_ar2
rcg sec17_5_ar2_cg
pbg sec17_5_ar2_bg
regress gs1 l.gs1 l2.gs10
pex sec17_5_gs1_mixed
rcg sec17_5_gs1_mixed_cg
pbg sec17_5_gs1_mixed_bg
regress dgs10 l.dgs10 l2.dgs10, vce(robust)
pex sec17_5_ar2_rob
regress dgs10 l.dgs10 l2.dgs10 dgs1 l.dgs1 l2.dgs1, vce(robust)
pex sec17_5_adl
rcg sec17_5_adl_cg

regress gs10 gs1 l.gs10 l.gs1
pex sec17_5_spu
newey gs10 gs1 l.gs10 l.gs1, lag(24)
pex sec17_5_spu_newey
rcg sec17_5_spu_cg
newey f2.dgs10 l.dgs10 l2.dgs10 dgs1 l.dgs1 l2.dgs1, lag(2)
pex sec17_5_impulse2
forvalues h = 0/4 {
    newey f(`h').dgs10 l(1/2).dgs10 l(0/2).dgs1, lag(4)
    pex sec17_5_impulse_h`h'
}

parity_close
