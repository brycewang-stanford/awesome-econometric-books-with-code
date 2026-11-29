* Principles of Econometrics (5th ed.), Chapter 3: interval estimation and
* hypothesis testing -- Stata reference run of chap03.do (Adkins and Hill).
clear all
do poe_setup.do
parity_open ch03
use "$poe/food", clear

* Example 3.1  Interval estimates (95% and 90%)
reg food_exp income
pex ex3_1
scalar tc975 = invttail(38, .025)
psc ex3_1_tc975 tc975
psc ex3_1_lb95 _b[income] - tc975*_se[income]
psc ex3_1_ub95 _b[income] + tc975*_se[income]
lincom income, level(90)
psc ex3_1_lb90 r(lb)
psc ex3_1_ub90 r(ub)

* Examples 3.2-3.6  t tests: H0 beta2 = 0, 5, 5.5, 15, 7.5
foreach c in 0 5 5.5 15 7.5 {
    local nm = subinstr("`c'", ".", "p", .)
    lincom income - `c'
    plc ex3_2_h`nm'
    psc ex3_2_h`nm'_t r(t)
}
* one- and two-tail p-values (Examples 3.3-3.6 continued)
psc ex3_3_p ttail(38, (_b[income]-5.5)/_se[income])
psc ex3_4_p 1 - ttail(38, (_b[income]-15)/_se[income])
psc ex3_5_p 2*ttail(38, abs((_b[income]-7.5)/_se[income]))
psc ex3_6_p 2*ttail(38, abs(_b[income]/_se[income]))
lincom _cons
plc ex3_6_cons

* Examples 3.7-3.9  A linear combination of parameters
lincom _cons + income*20
plc ex3_8
lincom _cons + income*20 - 250
plc ex3_9
psc ex3_9_t r(t)
psc ex3_9_p ttail(38, r(t))

* Appendix 3C  Monte Carlo: coverage of the 95% interval and rejection rate
* of the 5% right-tail test of H0: beta2 = 10 (the draws of Chapter 2)
local k = 0
foreach design in fixed_x random_x {
    local ++k
    import delimited using "$poe/mc_ch02_`design'.csv", clear asdouble
    if "`design'" == "fixed_x" gen double x = cond(i > 20, 20, 10)
    else gen double x = 15 + 1.6*z
    gen double y = 100 + 10*x + 50*u
    regress y x if rep == 1
    psc ex3c_`k'_`design'_t (_b[x]-10)/_se[x]
    statsby b2r=_b[x] se2r=_se[x], by(rep) clear nodots: regress y x
    gen cover = (10 >= b2r - invttail(38, 0.025)*se2r) & (10 <= b2r + invttail(38, 0.025)*se2r)
    gen reject = (b2r - 10)/se2r >= invttail(38, 0.05)
    summarize cover
    psc ex3c_`k'_`design'_cover r(mean)
    summarize reject
    psc ex3c_`k'_`design'_reject r(mean)
}
parity_close
