* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 9 (ch09.do).
* Simulated data and the CSV copies of the real data are written by ch09_answer_strategy.py.
do rd_setup.do
parity_open ch09

* Declaration 9.1: mean age from a sample of 3, HC2
import delimited using "$sim/d9_1.csv", clear asdouble
regress age if sim == 1, vce(hc2)
pex ex9_1
* Declaration 9.2: test of mean = 20
test _cons = 20
psc ex9_2 r(F)
pdiag ex9_1_diag, cmd(regress age) opts(vce(hc2)) term(_cons) inq(inq)

* Declaration 9.4: ten true means
forvalues k = 1/10 {
    import delimited using "$sim/d9_4_`k'.csv", clear asdouble
    pdiag ex9_4_m`k', cmd(regress age) opts(vce(hc2)) term(_cons) inq(inq)
}

* Declaration 9.5: Clingingsmith et al., difference in means and 500 bootstrap resamples
import delimited using "$csv/clingingsmith_etal.csv", clear asdouble
dimwelch views success
pex ex9_5
tempfile cl
save `cl'
import delimited using "$sim/d9_5_counts.csv", clear asdouble
merge 1:1 _n using `cl', nogenerate
tempname B
matrix `B' = J(500, 1, .)
forvalues b = 1/500 {
    quietly regress views success [fw = c`b']
    matrix `B'[`b', 1] = _b[success]
}
mata: st_numscalar("bse", sqrt(variance(st_matrix("`B'"))))
mata: st_numscalar("bmean", mean(st_matrix("`B'")))
pnum ex9_5_boot boot_se bse boot_mean bmean

* Declaration 9.6: unweighted and IPW estimators under two assignments
foreach t in d1 d2 {
    import delimited using "$sim/d9_6_`t'.csv", clear asdouble
    pdiag ex9_6_`t'_unweighted, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq)
    pdiag ex9_6_`t'_weighted, cmd(regress y z) cond([aw = ipw]) opts(vce(hc2)) term(z) inq(inq)
}
regress y z if sim == 1 [aw = ipw], vce(hc2)
pex ex9_6

* Declaration 9.7: Foos et al., observed estimate (CR2 by street) and randomization inference
import delimited using "$csv/foos_etal.csv", clear asdouble stringcols(2 3)
encode street, generate(st)
encode ward, generate(wd)
regress marked_register_2014 treat i.wd [aw = weights], vce(hc2 st, dfadjust)
pterm ex9_7_obs treat
matrix T = r(table)
local j = colnumb(T, "treat")
pnum ex9_7_p p T[4,`j'] lo T[5,`j'] hi T[6,`j']
scalar obs = abs(_b[treat])
tempfile foos
save `foos'
import delimited using "$sim/d9_7_assign.csv", clear asdouble
merge 1:1 _n using `foos', nogenerate
* ward probabilities: block_m streets of each ward's streets are treated
matrix M = (71, 47, 60, 48, 35, 39, 63, 32, 52)
bysort wd st: generate byte first = _n == 1
bysort wd: egen nst = total(first)
generate double p = M[1, wd] / nst
matrix R = J(500, 1, .)
forvalues r = 1/500 {
    quietly generate double w = cond(z`r' == 1, 1 / p, 1 / (1 - p))
    quietly regress marked_register_2014 z`r' i.wd [aw = w]
    matrix R[`r', 1] = _b[z`r']
    drop w
}
mata: R = st_matrix("R"); st_numscalar("ri", mean(abs(R) :>= st_numscalar("obs"))); st_numscalar("risd", sqrt(variance(R)))
psc ex9_7_ri ri
psc ex9_7_ri_sd risd

parity_close
