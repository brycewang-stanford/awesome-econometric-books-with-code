* Microeconometrics Using Stata (2nd ed.), Chapter 5: simulation -- Stata
* reference run of the regression experiments of mus205sim.do. The random
* draws come from mus_data.py (Stata's and NumPy's generators differ), so
* both programs fit the same samples; 1,000 replications of N = 150.
clear all
do mus_setup.do
parity_open ch05

* 5.7  OLS with skewed errors: y = 1 + b x + (chi2(1) - 1), x ~ chi2(1)
capture program drop chi2one
program define chi2one, rclass
    syntax [if] [in]
    marksample touse
    local beta = $mcbeta
    quietly {
        tempvar y
        gen double `y' = 1 + `beta'*a + b - 1 if `touse'
        regress `y' a if `touse'
        return scalar b2 = _b[a]
        return scalar se2 = _se[a]
        return scalar t2 = (_b[a]-2)/_se[a]
        return scalar r2 = abs((_b[a]-2)/_se[a]) > invttail(e(N)-2, .025)
    }
end
foreach beta in 2 2.1 {
    import delimited using "$mus/mc_ch05_chi2.csv", clear asdouble
    sort rep i
    local nm = subinstr("`beta'", ".", "p", .)
    global mcbeta `beta'
    mcrun chi2one, reps(1000) n(150) stats(b2 se2 t2 r2)
    foreach v in b2 se2 t2 r2 {
        summarize `v'
        file write pfile "sec5_7_b`nm'_`v',mean," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
    }
    if "`beta'" == "2" {
        centile t2, centile(2.5 97.5)
        psc sec5_7_t_p025 r(c_1)
        psc sec5_7_t_p975 r(c_2)
    }
}

* One large sample (N = 10,000) and a regressor measured with error
import delimited using "$mus/sim_ch05_chi2_large.csv", clear asdouble
generate y = 1 + 2*a + b - 1
regress y a
pex sec5_7_large
import delimited using "$mus/sim_ch05_measerr.csv", clear asdouble
generate xstar = 3*xs
generate y = 1*xstar + u
generate x = xstar + v
regress y x, noconstant
pex sec5_7_measerr

* 5.7  An endogenous regressor: x = z + u + v, y = 10 + 2x + u
capture program drop endogone
program define endogone, rclass
    syntax [if] [in]
    marksample touse
    quietly {
        tempvar x y
        gen double `x' = z + u + v if `touse'
        gen double `y' = 10 + 2*`x' + u if `touse'
        regress `y' `x' if `touse'
        return scalar b2 = _b[`x']
        return scalar se2 = _se[`x']
        test `x' = 0
        return scalar r2 = (r(p) < .05)
    }
end
import delimited using "$mus/mc_ch05_endog.csv", clear asdouble
sort rep i
mcrun endogone, reps(1000) n(150) stats(b2 se2 r2)
foreach v in b2 se2 r2 {
    summarize `v'
    file write pfile "sec5_7_endog_`v',mean," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
}
parity_close
