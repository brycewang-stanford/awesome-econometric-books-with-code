* Taddy, Business Data Science (2019), Chapter 5 -- Stata reference run.
* ORhealth.R (Oregon Health Insurance Experiment), paidsearch.R (eBay),
* RD.R (ad rank regression discontinuity), endo.R (simulated IV).
* Run ch05_experiments.py first: it writes the analysis files to $bds/csv.
* Packages: rdrobust.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$bds" == "" global bds "~/.cache/bds-data"
parity_open ch05

* 5.1 OHIE: difference in means (Welch), weighted difference
import delimited using "$bds/csv/ohie.csv", clear asdouble case(preserve)
ttest doc_any_12m, by(selected) unequal
pest sec5_1_ate `=r(mu_2) - r(mu_1)' r(se)
quietly summarize doc_any_12m [aw=weight] if selected == 1
local m1 = r(mean)
quietly summarize doc_any_12m [aw=weight] if selected == 0
psc sec5_1_ate_w `m1' - r(mean)

* all six responses: difference, z by people and by households
bysort selected household_id: gen byte firsthh = _n == 1
quietly count if firsthh & selected == 1
local h1 = r(N)
quietly count if firsthh & selected == 0
local h0 = r(N)
local args
foreach v in doc_any_12m doc_num_mod_12m er_any_12m er_num_mod_12m hosp_any_12m hosp_num_mod_12m {
    quietly ttest `v', by(selected) unequal
    local gam = r(mu_2) - r(mu_1)
    local zhh = `gam' / sqrt(r(sd_2)^2/`h1' + r(sd_1)^2/`h0')
    local args `args' gam_`v' `gam' z_`v' `=`gam'/r(se)' zhh_`v' `zhh'
}
pnum sec5_1_all `args'

* regression adjustment
regress doc_any_12m i.numhh selected
pex sec5_1_lin
foreach k in 2 3 {
    gen double x`k' = (numhh == `k')
    quietly summarize x`k'
    replace x`k' = x`k' - r(mean)
    gen double sx`k' = selected * x`k'
}
regress doc_any_12m selected x2 x3 sx2 sx3
pex sec5_1_linadj
regress doc_any_12m selected x2 x3 sx2 sx3, vce(cluster household_id)
pex sec5_1_cluster
preserve
sort household_id person_id
collapse (mean) yhh=doc_any_12m (first) selectedhh=selected x2 x3, by(household_id)
gen double sx2 = selectedhh * x2
gen double sx3 = selectedhh * x3
regress yhh selectedhh x2 x3 sx2 sx3
pex sec5_1_hh
restore

* logit with selected x numhh, discrete changes in probability
logit doc_any_12m i.selected##i.numhh
pex sec5_1_logit
margins, dydx(selected) at(numhh=(1 2 3))
matrix T = r(table)
local names : colfullnames T
local k 0
forvalues j = 1/`= colsof(T)' {
    if strpos("`: word `j' of `names''", "1.selected") & !strpos("`: word `j' of `names''", "0b.selected") {
        local ++k
        file write pfile "sec5_1_pdiff,numhh`k'," %21.0g (T[1,`j']) "," %21.0g (T[2,`j']) _n
    }
}
margins, dydx(selected)
matrix T = r(table)
file write pfile "sec5_1_pdiff,avg," %21.0g (T[1,2]) "," %21.0g (T[2,2]) _n

* two-stage least squares, by hand and with ivregress
regress medicaid i.numhh selected
pex sec5_1_stage1
predict double phat, xb
regress doc_any_12m i.numhh phat
pex sec5_1_stage2
ivregress 2sls doc_any_12m i.numhh (medicaid = selected), small
pex sec5_1_iv
ivregress 2sls doc_any_12m i.numhh (medicaid = selected), vce(robust)
pex sec5_1_iv_hc0
ivregress 2sls doc_any_12m i.numhh (medicaid = selected), vce(cluster household_id) small
pex sec5_1_iv_cl

* 5.2 paid search: difference in differences
import delimited using "$bds/csv/semavg.csv", clear asdouble case(preserve)
gen double dt = d * t
regress y d t dt
pex sec5_2_did
regress y d t dt, vce(cluster dma)
pex sec5_2_did_cl
regress y i.dma t dt
pest sec5_2_dma _b[dt] _se[dt]
keep dma t d y
reshape wide y, i(dma) j(t)
gen double r = y1 - y0
ttest r, by(d) unequal
pest sec5_2_diffs `=r(mu_2) - r(mu_1)' r(se) r(N_1)+r(N_2)

* 5.3 regression discontinuity
import delimited using "$bds/RD.csv", clear asdouble case(preserve)
gen byte above = score > 0
ttest y if abs(score) < 5 & score != 0, by(above) unequal
pest sec5_3_const `=r(mu_2) - r(mu_1)' r(se) r(N_1)+r(N_2)
gen double ts = treat * score
regress y treat score ts if score > -3 & score < 3
pex sec5_3_lin
regress y treat score ts if score > -3 & score < 3, vce(hc3)
pex sec5_3_lin_hc3
forvalues i = 1/50 {
    local h = 0.1 + (`i' - 1) * (5 - 0.1) / 49
    quietly regress y treat score ts if abs(score) < `h', vce(hc3)
    file write pfile "sec5_3_windows,h`i'," %21.0g (_b[treat]) "," %21.0g (_se[treat]) _n
}
rdrobust y score, c(0)
pnum sec5_3_rdrobust conventional e(tau_cl) bias_corrected e(tau_bc) se_conventional e(se_tau_cl) se_robust e(se_tau_rb) h e(h_l) b e(b_l)

* 5.4 simulated demand: OLS, two stages by hand, 2SLS
import delimited using "$bds/csv/endo.csv", clear asdouble case(preserve)
regress yobs pobs
pex sec5_4_ols
regress pobs z
predict double phat, xb
regress yobs phat
pex sec5_4_stage2
ivregress 2sls yobs (pobs = z), small
pex sec5_4_iv
regress yind pind
pex sec5_4_cf

parity_close
