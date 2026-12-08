* Murnane and Willett, Methods Matter, Chapter 12 (UCLA's page: original/stata/ch12.txt).
* Needs Becker and Ichino's pscore, atts and attnd (Stata Journal st0026_2:
* net install st0026_2, from(http://www.stata-journal.com/software/sj5-3)).
* The bootstrap resamples are NumPy's (python mwm_data.py writes them to $dd/csv).
clear all
do mw_setup.do
parity_open ch12

capture program drop pblocks
program define pblocks
    * pscore's table: number of blocks and the control/treated counts of each block
    args id
    quietly summarize b
    local nb = r(max)
    local out "n_blocks `nb'"
    forvalues k = 1/`nb' {
        quietly count if b == `k' & catholic == 0
        local out "`out' n0_`k' `r(N)'"
        quietly count if b == `k' & catholic == 1
        local out "`out' n1_`k' `r(N)'"
    }
    pnum `id' `out'
end

capture program drop pattsbs
program define pattsbs
    * atts on the 50 shared resamples ($dd/csv/<file>.csv: rep id count); export their sd
    args id file
    tempfile base draws res
    tempname post
    quietly save `base'
    quietly import delimited using "$dd/csv/`file'.csv", clear asdouble
    quietly save `draws'
    postfile `post' double att using `res'
    forvalues r = 1/50 {
        quietly use `draws' if rep == `r', clear
        quietly merge 1:1 id using `base', keep(match) nogenerate
        quietly expand count
        quietly atts math12 catholic, pscore(p) blockid(b)
        post `post' (r(atts))
    }
    postclose `post'
    quietly use `res', clear
    quietly summarize att
    psc `id' r(sd)
    quietly use `base', clear
end

capture program drop pblockfits
program define pblockfits
    args prefix
    quietly summarize b
    local nb = r(max)
    forvalues k = 1/`nb' {
        quietly regress math12 catholic if b == `k'
        pex `prefix'_slope_b`k'
    }
    regress math12 catholic i.b
    pex `prefix'_fe
    regress math12 catholic ibn.b, noconstant
    pex `prefix'_fe_nocons
    regress math12 catholic p
    pex `prefix'_p
end

use "$dd/ch12_catholic.dta", clear
pdetail ex12_1_sum_math12 math12
pdetail ex12_1_sum_catholic catholic
pby ex12_1_table math12, by(catholic)
pdetail ex12_1_faminc faminc8
pdetail ex12_1_faminc0 faminc8 if catholic == 0
pdetail ex12_1_faminc1 faminc8 if catholic == 1
tab faminc8 catholic, chi2
pnum ex12_1_tab chi2 r(chi2) p r(p)

egen catfaminc8 = cut(faminc8), at(1,9,11,13) icodes
pby ex12_2_var faminc8, by(catfaminc8) stats(N Var)
pby ex12_2_inc faminc8, by(catfaminc8 catholic) stats(N mean)
pby ex12_2_math math12, by(catfaminc8 catholic) stats(N mean)
forvalues k = 0/2 {
    quietly ttest faminc8 if catfaminc8 == `k', by(catholic)
    pttest ex12_2_ttest_inc`k'
    quietly ttest math12 if catfaminc8 == `k', by(catholic)
    pttest ex12_2_ttest_math`k'
    quietly regress math12 catholic if catfaminc8 == `k'
    pex ex12_2_ols`k'
}
regress math12 catholic
pex ex12_2_ols

pdetail ex12_3_sum_math8 math8
quietly correlate math8 catholic
psc ex12_3_corr r(rho)
ttest math8, by(catholic)
pttest ex12_3_ttest
egen catmath8 = cut(math8), at(30,38,44,51,80) icodes
pby ex12_3_math8 math8, by(catmath8 catholic)
forvalues k = 0/3 {
    quietly ttest math8 if catmath8 == `k', by(catholic)
    pttest ex12_3_ttest_m`k'
}
pby ex12_3_cells math12, by(catfaminc8 catmath8) stats(N mean)
pby ex12_3_cells_cath math12 if catholic == 1, by(catfaminc8 catmath8) stats(N mean)
forvalues i = 0/2 {
    forvalues j = 0/3 {
        quietly regress math12 catholic if catfaminc8 == `i' & catmath8 == `j'
        pex ex12_3_slope_`i'_`j'
    }
}

regress math12 catholic i.catfaminc8##i.catmath8
pex ex12_4_cells
regress math12 catholic ibn.catfaminc8#ibn.catmath8, noconstant
pex ex12_4_cells_nocons

recode faminc8 (1=0) (2=.5) (3=2) (4=4) (5=6.25) (6=8.75) ///
    (7=12.5) (8=17.5) (9=22.5) (10=30) (11=42.5) (12=62.5), gen(inc8)
gen mathfam = math8*inc8
regress math12 inc8 math8 mathfam catholic
pex ex12_5_ols

logit catholic inc8 math8 mathfam
pex ex12_6_logit_a
gen inc8sq = inc8*inc8
logit catholic inc8 math8 mathfam inc8sq
pex ex12_6_logit_b
predict p
pdetail ex12_6_p p
pdetail ex12_6_p0 p if catholic == 0
pdetail ex12_6_p1 p if catholic == 1
drop p

pscore catholic inc8 math8 mathfam, logit pscore(p) blockid(b) numblo(5)
pblocks ex12_7_pscore_5
drop p b

pscore catholic inc8 inc8sq math8 mathfam, logit pscore(p) blockid(b) numblo(5)
pblocks ex12_8_pscore_5sq
pby ex12_8_table_pscore p, by(b catholic) stats(N mean)
foreach v in inc8 math8 math12 {
    pby ex12_8_table_`v' `v', by(b catholic) stats(N mean)
}
forvalues k = 1/6 {
    quietly ttest math12 if b == `k', by(catholic)
    pttest ex12_9_ttest_b`k'
}
atts math12 catholic, pscore(p) blockid(b)
file write pfile "ex12_10_atts,ATT," %21.0g (r(atts)) "," %21.0g (r(seatts)) _n
pattsbs ex12_10_atts_bs ch12_boot5
pblockfits ex12_11
drop p b

pscore catholic inc8 inc8sq math8 mathfam fhowfar mhowfar fight8 nohw8 ///
    disrupt8 riskdrop8, logit pscore(p) blockid(b) numblo(10)
pblocks ex12_12_pscore_10
logit catholic inc8 inc8sq math8 mathfam fhowfar mhowfar fight8 nohw8 disrupt8 riskdrop8
pex ex12_12_logit
pdetail ex12_12_p p
pdetail ex12_12_p0 p if catholic == 0
pdetail ex12_12_p1 p if catholic == 1
pby ex12_12_table_p p, by(b catholic) stats(N mean)
pby ex12_12_table_math12 math12, by(b catholic) stats(N mean)
forvalues k = 1/5 {
    quietly ttest math12 if b == `k', by(catholic)
    pttest ex12_12_ttest_b`k'
}
atts math12 catholic, pscore(p) blockid(b)
file write pfile "ex12_13_atts,ATT," %21.0g (r(atts)) "," %21.0g (r(seatts)) _n
pattsbs ex12_13_atts_bs ch12_boot10
pblockfits ex12_13

attnd math12 catholic, pscore(p) comsup
pnum ex12_14_attnd att r(attnd) se r(seattnd)

gen pscorewgt = 1/p
replace pscorewgt = 1/(1-p) if catholic == 0
gen pmath12 = pscorewgt*math12
forvalues c = 0/1 {
    quietly total pmath12 if catholic == `c'
    local pm`c' = _b[pmath12]
    quietly total pscorewgt if catholic == `c'
    local w`c' = _b[pscorewgt]
}
pnum ex12_15_totals pmath12_0 `pm0' pmath12_1 `pm1' w_0 `w0' w_1 `w1'
psc ex12_15_ate `pm1'/`w1' - `pm0'/`w0'
psumm ex12_15_mean0 math12 if catholic == 0 [aw=pscorewgt]
psumm ex12_15_mean1 math12 if catholic == 1 [aw=pscorewgt]
regress math12 catholic [aw=pscorewgt]
pex ex12_15_wls
psc ex12_15_ipw _b[catholic]
gen w = sqrt(pscorewgt)
gen wmath12 = w*math12
gen wcatholic = w*catholic
regress wmath12 w wcatholic, noconstant
pex ex12_15_transformed

parity_close
