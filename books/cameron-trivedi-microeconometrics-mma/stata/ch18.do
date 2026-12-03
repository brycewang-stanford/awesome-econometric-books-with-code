* Cameron and Trivedi, Chapter 18 -- unobserved heterogeneity in duration
* models (mma18p1heterogeneity.do): exponential and Weibull PH models with
* gamma and inverse-Gaussian frailty, and Cox-Snell residuals.
clear all
do mma_setup.do
parity_open ch18

capture program drop colsum
program define colsum
    args id v
    quietly summarize `v'
    pnum `id' mean r(mean) sd r(sd) min r(min) max r(max)
end

capture program drop csplot
program define csplot
    * Cox-Snell residuals and -ln of their K-M survivor, as the book
    args id
    predict resid, csnell
    colsum `id'_csnell resid
    stset resid, fail(censor1)
    sts generate survivor = s
    generate cumhaz = -ln(survivor)
    colsum `id'_csnell_cumhaz cumhaz
    drop resid survivor cumhaz
    stset spell, fail(censor1=1)
end

use "$mma/ema1996.dta", clear
gen RR = reprate
gen DR = disrate
gen UI = ui
gen RRUI = RR*UI
gen DRUI = DR*UI
gen LOGWAGE = logwage
global xlist RR DR UI RRUI DRUI LOGWAGE tenure slack abolpos explose stateur /*
    */ houshead married female child ychild nonwhite age schlt12 schgt12 smsa /*
    */ bluecoll mining constr transp trade fire services pubadmin year85 year87 /*
    */ year89 midatl encen wncen southatl escen wscen mountain pacific
stset spell, fail(censor1=1)

* ---- Table 18.1 ----
streg $xlist, nolog nohr dist(exponential) robust
pex ex18_9_exponential
psc ex18_9_exponential_ll e(ll)
csplot ex18_9_exponential
streg $xlist, nolog nohr dist(exponential) frailty(gamma) robust
pex ex18_9_exponential_gamma
pnum ex18_9_exponential_gamma_aux ln_the _b[/lntheta] se_ln_the _se[/lntheta]
psc ex18_9_exponential_gamma_ll e(ll)
csplot ex18_9_exponential_gamma

* ---- Table 18.2 ----
streg $xlist, nolog nohr dist(weibull) robust
pex ex18_9_weibull
pnum ex18_9_weibull_aux ln_p _b[/ln_p] se_ln_p _se[/ln_p]
psc ex18_9_weibull_ll e(ll)
csplot ex18_9_weibull
streg $xlist, nolog nohr dist(weibull) frailty(invgauss) robust
pex ex18_9_weibull_ig
pnum ex18_9_weibull_ig_aux ln_p _b[/ln_p] se_ln_p _se[/ln_p] ln_the _b[/lntheta] se_ln_the _se[/lntheta]
psc ex18_9_weibull_ig_ll e(ll)
csplot ex18_9_weibull_ig

parity_close
