* Cameron and Trivedi, Chapter 19 -- competing risks of unemployment exit
* (mma19p1comprisks.do): exponential, Weibull, Weibull with inverse-Gaussian
* frailty and Cox cause-specific hazards for three exit routes.
clear all
do mma_setup.do
parity_open ch19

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

forvalues r = 1/3 {
    stset spell, fail(censor`r'=1)
    streg $xlist, nolog nohr robust dist(exponential)
    pex ex19_4_exponential_r`r'
    psc ex19_4_exponential_r`r'_ll e(ll)
    streg $xlist, nolog nohr robust dist(weibull)
    pex ex19_4_weibull_r`r'
    pnum ex19_4_weibull_r`r'_aux ln_p _b[/ln_p] se_ln_p _se[/ln_p]
    psc ex19_4_weibull_r`r'_ll e(ll)
}
forvalues r = 1/3 {
    stset spell, fail(censor`r'=1)
    streg $xlist, nolog nohr robust dist(weibull) frailty(invgauss)
    pex ex19_4_weibull_ig_r`r'
    pnum ex19_4_weibull_ig_r`r'_aux ln_p _b[/ln_p] se_ln_p _se[/ln_p] /*
        */ ln_the _b[/lntheta] se_ln_the _se[/lntheta]
    psc ex19_4_weibull_ig_r`r'_ll e(ll)
}
forvalues r = 1/3 {
    stset spell, fail(censor`r'=1)
    stcox $xlist, nolog nohr robust basesurv(survrisk`r') basechazard(chrisk`r')
    pex ex19_4_cox_r`r'
    psc ex19_4_cox_r`r'_ll e(ll)
    local outh
    local outs
    foreach s in 1 2 5 10 20 28 {
        quietly summarize chrisk`r' if _t <= `s'
        local outh `outh' t`s' `: di %21.0g r(max)'
        quietly summarize survrisk`r' if _t <= `s'
        local outs `outs' t`s' `: di %21.0g r(min)'
    }
    pnum ex19_4_cox_r`r'_basechazard `outh'
    pnum ex19_4_cox_r`r'_basesurv `outs'
}

parity_close
