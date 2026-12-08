* Khandker, Koolwal and Samad, Handbook on Impact Evaluation, Chapter 16:
* regression discontinuity (original/rd.do), in Stata 18 syntax: the
* user-written locpoly becomes the built-in lpoly (triangle kernel, half-width
* 3, degree 1), and the old bootstrap "cmd" exp syntax becomes a loop over
* resamples drawn by NumPy (python ch16_regression_discontinuity.py writes
* them to $dd/csv), so that both programs use the same resamples.
clear all
do hie_setup.do
parity_open ch16

capture program drop rd_sharp
program define rd_sharp, rclass
    args outcome
    tempvar outrd1 outrd0
    lpoly `outcome' lnland if hhland<50, generate(`outrd1') at(lnland) nograph kernel(triangle) bwidth(3) degree(1)
    lpoly `outcome' lnland if hhland>=50, generate(`outrd0') at(lnland) nograph kernel(triangle) bwidth(3) degree(1)
    summarize `outrd1' if hhland>=45 & hhland<50, meanonly
    local outcome1 = r(mean)
    summarize `outrd0' if hhland>=50 & hhland<55, meanonly
    return scalar diff_outcome = `outcome1' - r(mean)
end

capture program drop rd_fuzzy
program define rd_fuzzy, rclass
    args treatment outcome
    tempvar treatrd1 treatrd0 outrd1 outrd0
    foreach v in treat out {
        local y = cond("`v'" == "treat", "`treatment'", "`outcome'")
        lpoly `y' lnland if hhland<50, generate(``v'rd1') at(lnland) nograph kernel(triangle) bwidth(3) degree(1)
        lpoly `y' lnland if hhland>=50, generate(``v'rd0') at(lnland) nograph kernel(triangle) bwidth(3) degree(1)
        summarize ``v'rd1' if hhland>=45 & hhland<=55, meanonly
        local `v'1 = r(mean)
        summarize ``v'rd0' if hhland>=45 & hhland<=55, meanonly
        local `v'0 = r(mean)
    }
    return scalar impact = (`out1' - `out0') / (`treat1' - `treat0')
end

capture program drop prdboot
program define prdboot
    * the 100 shared resamples ($dd/csv/<file>.csv: rep row count): bootstrap se and t
    args id file stat cmd
    local est = `stat'
    tempfile base draws res
    tempname post
    quietly save `base'
    quietly import delimited using "$dd/csv/`file'.csv", clear asdouble
    quietly save `draws'
    postfile `post' double b using `res'
    forvalues r = 1/100 {
        quietly use `draws' if rep == `r', clear
        quietly merge 1:1 row using `base', keep(match) nogenerate
        quietly expand count
        quietly `cmd'
        post `post' (`stat')
    }
    postclose `post'
    quietly use `res', clear
    quietly summarize b
    pnum `id' se r(sd) t (`est')/r(sd)
    quietly use `base', clear
end

*** sharp discontinuity
hie_use hh_98
drop if (hhland<50 & (dmmfd==0|dfmfd==0))|(hhland>=50 & (dmmfd==1|dfmfd==1))
gen long row = _n
quietly rd_sharp lexptot
pnum ex16_1 impact r(diff_outcome) N _N
prdboot ex16_1_se ch16_sharp r(diff_outcome) "rd_sharp lexptot"

*** fuzzy discontinuity
hie_use hh_98
gen long row = _n
quietly rd_fuzzy dmmfd lexptot
pnum ex16_2_m impact r(impact)
prdboot ex16_2_m_se ch16_fuzzy_m r(impact) "rd_fuzzy dmmfd lexptot"
quietly rd_fuzzy dfmfd lexptot
pnum ex16_2_f impact r(impact)
prdboot ex16_2_f_se ch16_fuzzy_f r(impact) "rd_fuzzy dfmfd lexptot"

parity_close
