* Angrist and Pischke, Mostly Harmless Econometrics (2009), Chapter 7 --
* Stata reference run. Table 7.1.1 (Angrist, Chernozhukov and Fernandez-Val
* 2006 census extracts; the community code's qreg loop) and the quantile
* regression panel of Table 7.2.1 (JTPA men, Abadie, Angrist and Imbens
* 2002, whose Matlab code is replaced by qreg). Run `python mhe_data.py` first.
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mhe" == "" {
    local cache : env MHE_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mhe-data"
    global mhe "`cache'"
}
parity_open ch07

* Table 7.1.1  Quantile regression coefficients for schooling in the 1980,
*              1990 and 2000 censuses (sampling weights; qreg's robust
*              standard errors, the default with pweights)
foreach year in 80 90 00 {
    use "$mhe/census`year'", clear
    summ logwk
    psc ex7_1_1_`year'_n r(N)
    psc ex7_1_1_`year'_mean r(mean)
    psc ex7_1_1_`year'_sd r(sd)
    foreach tau of numlist 10 25 50 75 90 {
        qreg logwk educ black exper exper2 [pweight = perwt], q(`tau')
        pex ex7_1_1_`year'_q`tau'
    }
    regress logwk educ black exper exper2 [pweight = perwt]
    pex ex7_1_1_`year'_ols
    psc ex7_1_1_`year'_rmse e(rmse)
}

* Table 7.2.1  Quantile regression estimates of the effect of training on
*              the earnings of JTPA men (qreg's default standard errors)
infile id earnings assignmt training male hsorged black hispanic married ///
    wkless13 afdc age2225 age2629 age3035 age3644 age4554 class_tr ojt_jsa ///
    f2sms using "$mhe/jtpa.raw", clear
keep if male == 1
local x "hsorged black hispanic married wkless13 class_tr ojt_jsa age2225 age2629 age3035 age3644 age4554 f2sms"
reg earnings training `x'
pex ex7_2_1_ols
foreach tau of numlist 15 25 50 75 85 {
    qreg earnings training `x', q(`tau')
    pex ex7_2_1_q`tau'
    qreg earnings training, q(`tau')
    pex ex7_2_1_q`tau'_nox
    * the check function at this solution (the solution is not unique)
    predict double u_`tau', residuals
    gen double rho_`tau' = u_`tau' * (`tau'/100 - (u_`tau' < 0))
    quietly summarize rho_`tau'
    psc ex7_2_1_q`tau'_nox_obj r(sum)
}

parity_close
