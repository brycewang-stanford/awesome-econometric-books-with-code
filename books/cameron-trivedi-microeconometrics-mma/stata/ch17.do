* Cameron and Trivedi, Chapter 17 -- duration data: Kaplan-Meier and
* Nelson-Aalen estimates (mma17p1km.do, mma17p2kmextra.do) and the
* exponential, Weibull, Gompertz and Cox regressions of unemployment
* duration (mma17p4duration.do). mma17p3weib.do only draws a figure.
clear all
do mma_setup.do
parity_open ch17

capture program drop colsum
program define colsum
    * the summary of an sts-generated column, as the book's -summarize-
    args id v
    quietly summarize `v'
    pnum `id' mean r(mean) sd r(sd) min r(min) max r(max)
end

capture program drop attimes
program define attimes
    * the step function at t: min (survivor) / max (cum. hazard) over dur <= t
    args id v t stat times
    local out
    foreach s of local times {
        quietly summarize `v' if `t' <= `s'
        local out `out' t`s' `: di %21.0g r(`stat')'
    }
    pnum `id' `out'
end

* ---- 17.5.1 Figure 17.1: strike durations ----
use "$mma/strkdur.dta", clear
stset dur
sts gen surv = s
sts gen lbsurv = lb(s)
sts gen ubsurv = ub(s)
sts gen cumhaz = na
sts gen haz = h
foreach v in surv lbsurv ubsurv cumhaz haz {
    colsum sec17_5_strike_`v' `v'
}
attimes sec17_5_strike_s_at surv dur min "5 10 20 50 100 200"
attimes sec17_5_strike_na_at cumhaz dur max "5 10 20 50 100 200"

* ---- 17.5.1 Table 17.1: the small example ----
clear
input duration failed
10 1
end
expand 6
local add "15 0 4 20 1 5 25 0 3 30 1 2 35 0 1 40 1 1 45 0 30 50 1 28"
tokenize `add'
while "`1'" != "" {
    local nobs = _N + `3'
    set obs `nobs'
    replace duration = `1' if missing(duration)
    replace failed = `2' if missing(failed)
    macro shift 3
}
stset duration, fail(failed=1)
stsum
pnum sec17_5_toy_stsum time_at_risk r(risk) incidence r(ir) median r(p50)
sts gen s = s
sts gen ses = se(s)
sts gen na = na
local out
local outse
local outna
foreach t in 10 20 30 40 50 {
    quietly summarize s if duration <= `t'
    local out `out' s`t' `: di %21.0g r(min)'
    if `t' < 50 {
        quietly summarize ses if duration == `t'
        local outse `outse' se`t' `: di %21.0g r(mean)'
    }
    quietly summarize na if duration <= `t'
    local outna `outna' h`t' `: di %21.0g r(max)'
}
pnum sec17_5_toy_km `out' `outse'
pnum sec17_5_toy_na `outna'
pnum sec17_5_toy_byhand cumhaz1 6/80 cumhaz2 6/80+5/70 cumhaz3 6/80+5/70+2/62 /*
    */ surv1 1-6/80 surv2 (1-6/80)*(1-5/70) surv3 (1-6/80)*(1-5/70)*(1-2/62)

* ---- 17.11 Table 17.7, Figure 17.5: unemployment duration ----
use "$mma/ema1996.dta", clear
stset spell, fail(censor1=1)
sts gen surv = s
sts gen lbsurv = lb(s)
sts gen ubsurv = ub(s)
sts gen cumhaz = na
sts gen secumhaz = se(na)
sts gen haz = h
foreach v in surv lbsurv ubsurv cumhaz haz {
    colsum sec17_11_km_`v' `v'
}
local T "1 2 3 5 10 15 20 28"
attimes sec17_11_km_s_at surv spell min "`T'"
attimes sec17_11_km_na_at cumhaz spell max "`T'"
attimes sec17_11_km_na_se_at secumhaz spell max "`T'"
sts gen survui = s, by(ui)
sts gen cumhazui = na, by(ui)
forvalues g = 0/1 {
    preserve
    keep if ui == `g'
    attimes sec17_11_km_ui`g'_s_at survui spell min "`T'"
    attimes sec17_11_km_ui`g'_na_at cumhazui spell max "`T'"
    restore
}

* ---- 17.11 Table 17.6: exponential, Weibull, Gompertz and Cox ----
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
streg $xlist, nohr robust dist(exponential)
pex ex17_11_exponential
psc ex17_11_exponential_ll e(ll)
streg $xlist, nohr robust dist(weibull)
pex ex17_11_weibull
pnum ex17_11_weibull_aux ln_p _b[/ln_p] se_ln_p _se[/ln_p]
psc ex17_11_weibull_ll e(ll)
streg $xlist, nohr robust dist(gompertz)
pex ex17_11_gompertz
pnum ex17_11_gompertz_aux gamma _b[/gamma] se_gamma _se[/gamma]
psc ex17_11_gompertz_ll e(ll)
stcox $xlist, nohr robust
pex ex17_11_cox
psc ex17_11_cox_ll e(ll)

parity_close
