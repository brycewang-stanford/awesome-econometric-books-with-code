* CORE Doing Economics, Project 11 -- willingness to pay (ch11.do).
clear all
do ce_setup.do
parity_open ch11

import excel using "$ce/doing-economics-datafile-working-in-excel-project-11.xlsx", ///
    sheet("Data") firstrow clear

* 11.1 recodes and scales
foreach v in cog_2 cog_5 scepticism_6 scepticism_7 {
    replace `v' = 6 - `v'
}
foreach m in min max {
    gen double WTP_pl`m'_euro = .
    local j = 0
    foreach e in 48 72 84 108 156 192 252 324 432 540 720 960 1200 1440 {
        local ++j
        replace WTP_pl`m'_euro = `e' if WTP_pl`m' == `j'
    }
}
local climate scepticism_2 scepticism_6 scepticism_7
local gov_intervention cog_1 cog_2 cog_3 cog_4 cog_5 cog_6
local pro_environment PN_1 PN_2 PN_3 PN_4 PN_6 PN_7
foreach s in climate gov_intervention pro_environment {
    egen double `s' = rowmean(``s'')
    correlate ``s''
    matrix C = r(C)
    pmat sec11_1_corr_`s' C r
    alpha ``s'', asis
    scalar sc_`s' = r(alpha)
}
pnum sec11_1_alpha climate sc_climate gov_intervention sc_gov_intervention pro_environment sc_pro_environment

* balance across formats
foreach v in sex age kids_nr hhnetinc member education {
    tabulate `v' abst_format, matcell(M)
    mata: M = st_matrix("M"); st_matrix("M", M :/ colsum(M))
    pmat sec11_1_balance_`v' M p
}
foreach v in climate gov_intervention pro_environment {
    foreach st in mean sd min max {
        local p = cond("`st'" == "sd", "std", "`st'")
        pcol sec11_1_scales `st' `v', by(abst_format) prefix(`p'_`v'_)
    }
}

* 11.2 average WTP
egen double wtp_average = rowmean(WTP_plmin_euro WTP_plmax_euro)
gen byte gender = sex != "female"
summarize wtp_average, detail
pnum sec11_2_wtp mean r(mean) median r(p50) N r(N)
pwcorr wtp_average education gender climate gov_intervention pro_environment
matrix C = r(C)
matrix C = C[1..., 1]
pmat sec11_2_corr C r

* referendum votes by cost: no, yes, abstain, share yes, share yes excluding abstentions
preserve
keep if DC_ref_outcome != ""
gen v = cond(DC_ref_outcome == "do not support referendum and no pay", "no", ///
    cond(DC_ref_outcome == "support referendum and pay", "yes", "abstain"))
contract costs v
reshape wide _freq, i(costs) j(v) string
foreach v in no yes abstain {
    replace _freq`v' = 0 if missing(_freq`v')
}
gen double prop_yes = _freqyes/(_freqno + _freqyes + _freqabstain)
gen double prop_yes_ex = _freqyes/(_freqno + _freqyes)
sort costs
local k = 0
forvalues i = 1/`=_N' {
    foreach v in _freqno _freqyes _freqabstain prop_yes prop_yes_ex {
        local ++k
        file write pfile "sec11_2_referendum,v`k'," %21.0g (`v'[`i']) ",0" _n
    }
}
restore

* referendum yes-voters' costs vs ladder average WTP
preserve
keep if DC_ref_outcome == "support referendum and pay"
keep costs
rename costs x
gen byte g = 0
tempfile dc
save `dc'
restore
keep if !missing(wtp_average)
keep wtp_average
rename wtp_average x
gen byte g = 1
append using `dc'
summarize x if g == 0, detail
scalar sc_m0 = r(mean)
scalar sc_s0 = r(sd)
scalar sc_n0 = r(N)
scalar sc_med0 = r(p50)
summarize x if g == 1
pnum sec11_2_samples dc_mean sc_m0 dc_sd sc_s0 dc_n sc_n0 dc_median sc_med0 pl_mean r(mean) pl_sd r(sd) pl_n r(N)
ttest x, by(g) unequal
ptt sec11_2_ttest 5

parity_close
