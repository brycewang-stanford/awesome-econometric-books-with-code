* Regression Analysis of Count Data (2nd ed.), Chapter 13 -- Stata reference
* run of racd13.do. The simulated samples are NumPy's (python
* ch13_measurement_error.py writes them to the cache). Left out: rcal, simex,
* qvf and cme (no StatsPAI counterpart), the negative binomial runs marked
* "not in book", the tabulations and graphs.
clear all
do racd_setup.do
parity_open ch13

foreach p in n c {
    local f = cond("`p'" == "n", "normal", "chi2")
    import delimited using "$racd/sim_ch13_`f'.csv", clear asdouble
    psum sec13_5_`p'_summ y x1star x1 z x2
    regress ylinear x1star x2
    pex sec13_5_`p'_ols_true
    regress ylinear x1 x2
    pex sec13_5_`p'_ols_naive
    poisson y x1star x2
    pex sec13_5_`p'_true
    poisson y x1 x2
    pex sec13_5_`p'_naive
    gmm (y - exp({xb:x1 x2} + {b0})), instruments(z x2) onestep
    pall sec13_5_`p'_nl2sls
}

parity_close
