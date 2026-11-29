* Principles of Econometrics (5th ed.), Chapter 16: qualitative and limited
* dependent variable models -- Stata reference run of chap16.do (Adkins and
* Hill).
clear all
do poe_setup.do
parity_open ch16

* Example 16.2  A linear probability model of choosing to drive
use "$poe/transport", clear
regress auto dtime, vce(robust)
pex ex16_2
lincom _cons + dtime
plc ex16_2_p1

* Example 16.3  Probit by maximum likelihood with three observations
preserve
clear
input y x
  1 1.5
  1 0.6
  0 0.7
end
probit y x
pex ex16_3
restore

* Examples 16.4-16.5  The transportation probit
probit auto dtime
pex ex16_4
psc ex16_4_ll e(ll)
nlcom normal(_b[_cons])
pnl ex16_4_p0
nlcom normalden(_b[_cons]+_b[dtime]*2)*_b[dtime]
pnl ex16_4_me2
nlcom normal(_b[_cons]+_b[dtime]*3)
pnl ex16_4_p3
summarize dtime
scalar xbar = r(mean)
nlcom normalden(_b[_cons]+_b[dtime]*xbar)*_b[dtime]
pnl ex16_5_me_xbar
margins, dydx(dtime) atmeans
pmg ex16_5_mem
margins, dydx(dtime)
pmg ex16_5_ame
margins, at(dtime=3)
pmg ex16_5_p3
margins, dydx(dtime) at(dtime=2)
pmg ex16_5_me2

* Examples 16.6-16.8  Coke or Pepsi: LPM, probit, logit; tests; LR tests
use "$poe/coke", clear
regress coke pratio disp_coke disp_pepsi, vce(robust)
pex ex16_6_lpm
margins, at(pratio=1.1 disp_coke=0 disp_pepsi=0)
pmg ex16_6_lpm_p
foreach m in probit logit {
    `m' coke pratio disp_coke disp_pepsi
    pex ex16_6_`m'
    psc ex16_6_`m'_ll e(ll)
    estat classification
    psc ex16_6_`m'_correct r(P_corr)
    margins, dydx(pratio)
    pmg ex16_6_`m'_ame
    margins, dydx(pratio) at(pratio=1.1 disp_coke=0 disp_pepsi=0)
    pmg ex16_6_`m'_me
    margins, at(pratio=1.1 disp_coke=0 disp_pepsi=0)
    pmg ex16_6_`m'_p
}
probit coke pratio disp_coke disp_pepsi
test disp_coke
psc ex16_7_chi2a r(chi2)
test disp_coke + disp_pepsi = 0
psc ex16_7_chi2b r(chi2)
lincom disp_coke + disp_pepsi
plc ex16_7_lincom
test disp_coke disp_pepsi
psc ex16_7_chi2c r(chi2)
test pratio disp_coke disp_pepsi
psc ex16_7_chi2d r(chi2)
scalar lnlu = e(ll)
gen disp = disp_pepsi - disp_coke
local k = 0
foreach spec in "pratio disp_pepsi" "pratio disp" "pratio" "" {
    local ++k
    quietly probit coke `spec'
    psc ex16_8_lr`k' 2*(lnlu - e(ll))
}

* Example 16.9  An endogenous regressor in a binary choice model
use "$poe/mroz", clear
gen exper2 = exper^2
reg lfp educ exper exper2 kidsl6 age, vce(robust)
pex ex16_9_lpm
reg educ exper exper2 kidsl6 age mothereduc
pex ex16_9_first
predict vhat, resid
ivregress 2sls lfp (educ=mothereduc) exper exper2 kidsl6 age, vce(robust) small
endoglast
pex ex16_9_iv
reg lfp educ exper exper2 kidsl6 age vhat, vce(robust)
pex ex16_9_cf
ivprobit lfp (educ=mothereduc) exper exper2 kidsl6 age
pex ex16_9_ivprobit, eq(lfp)

* Example 16.12  Multinomial logit: choice of postsecondary education
use "$poe/nels_small", clear
mlogit psechoice grades, baseoutcome(1)
pex ex16_12_cc, eq(2)
pex ex16_12_coll, eq(3)
foreach g in 6.64 2.635 {
    local nm = subinstr("`g'", ".", "p", .)
    margins, at(grades=`g')
    pmg ex16_12_p_`nm'
    margins, dydx(grades) at(grades=`g')
    pmg ex16_12_me_`nm'
}
margins, dydx(grades)
pmg ex16_12_ame

* Example 16.13  Conditional logit: soft drink choice
preserve
use "$poe/cola", clear
sort id, stable
by id: gen alt = _n
label define brandlabel 1 "Pepsi" 2 "SevenUp" 3 "Coke"
label values alt brandlabel
asclogit choice price, case(id) alternatives(alt) basealternative(Coke)
psc ex16_13_ll e(ll)
matrix bcl = e(b)
matrix Vcl = e(V)
local ncl = e(N)
foreach tag in mean at {
    if "`tag'" == "mean" estat mfx
    else estat mfx, at(Coke:price=1.10 Pepsi:price=1 SevenUp:price=1.25)
    foreach j in Pepsi SevenUp Coke {
        scalar `tag'pr`j' = r(pr_`j')
        matrix `tag'm`j' = r(`j')
    }
}
* the probabilities, and dP_j/dprice_k (k = Pepsi, SevenUp, Coke) with their SEs
local Pepsi pepsi
local SevenUp sevenup
local Coke coke
foreach tag in mean at {
    foreach j in Pepsi SevenUp Coke {
        psc ex16_13_`tag'_pr_``j'' `tag'pr`j'
        matrix bm = (`tag'm`j'[1,1], `tag'm`j'[2,1], `tag'm`j'[3,1])
        matrix colnames bm = m1 m2 m3
        matrix Vm = J(3, 3, 0)
        forvalues k = 1/3 {
            matrix Vm[`k', `k'] = `tag'm`j'[`k', 2]^2
        }
        matrix rownames Vm = m1 m2 m3
        matrix colnames Vm = m1 m2 m3
        ereturn post bm Vm, obs(`ncl')
        pex ex16_13_`tag'_mfx_``j''
    }
}
* the coefficients, in the order price, pepsi, sevenup
matrix colnames bcl = price pepsi sevenup
matrix coleq bcl = _ _ _
matrix colnames Vcl = price pepsi sevenup
matrix coleq Vcl = _ _ _
matrix rownames Vcl = price pepsi sevenup
matrix roweq Vcl = _ _ _
ereturn post bcl Vcl, obs(`ncl')
pex ex16_13
restore

* Example 16.14  Ordered probit
oprobit psechoice grades
pall ex16_14
foreach g in 6.64 2.635 {
    local nm = subinstr("`g'", ".", "p", .)
    margins, dydx(grades) at(grades=`g')
    pmg ex16_14_me_`nm'
}

* Example 16.15  Poisson regression of doctor visits
use "$poe/rwm88_small", clear
poisson docvis age female public
pex ex16_15
foreach a in 30 50 70 {
    nlcom exp(_b[_cons] + _b[age]*`a' + _b[female] + _b[public])*_b[age]
    pnl ex16_15_me_age`a'
    nlcom exp(_b[_cons] + _b[age]*`a' + _b[female] + _b[public]) - exp(_b[_cons] + _b[age]*`a' + _b[female])
    pnl ex16_15_public`a'
}
margins, dydx(age) at(age=(30 50 70) female=1 public=1)
pmg ex16_15_margins_age
gen docvishat = exp(_b[_cons] + _b[age]*age + _b[female]*female + _b[public]*public)
gen dochat = round(docvishat)
correlate dochat docvis
psc ex16_15_corr r(rho)

* Example 16.16  Tobit: married women's hours
use "$poe/mroz", clear
regress hours educ exper age kidsl6
pex ex16_16_ols
regress hours educ exper age kidsl6 if hours > 0
pex ex16_16_ols_pos
tobit hours educ exper age kidsl6, ll
pex ex16_16_tobit
psc ex16_16_sigma sqrt(e(b)[1, colnumb(e(b), "/:var(e.hours)")])
margins, dydx(educ) atmeans at(kidsl6=1) predict(ystar(0,.))
pmg ex16_16_me_ystar
margins, dydx(educ) atmeans at(kidsl6=1) predict(e(0,.))
pmg ex16_16_me_e

* Example 16.17  Heckit: the wage equation with sample selection
use "$poe/mroz", clear
generate lwage = ln(wage)
regress lwage educ exper if hours > 0
pex ex16_17_ols
generate kids = kidsl6+kids618 > 0 if !missing(kidsl6, kids618)
probit lfp age educ kids mtr
pex ex16_17_probit
predict w, xb
generate imr = normalden(w)/normal(w)
regress lwage educ exper imr
pex ex16_17_imr
heckman lwage educ exper, select(lfp=age educ kids mtr) twostep
pex ex16_17_heckit, eq(lwage)
pex ex16_17_heckit_sel, eq(lfp)
psc ex16_17_heckit_lambda e(lambda)
heckman lwage educ exper, select(lfp=age educ kids mtr)
pex ex16_17_ml, eq(lwage)
pex ex16_17_ml_sel, eq(lfp)
psc ex16_17_ml_ll e(ll)

* Appendix 16D  Monte Carlo of the Tobit model: y* = -9 + x + 4 e, y = max(y*, 0)
capture program drop tobone
program define tobone, rclass
    syntax [if] [in]
    marksample touse
    quietly {
        reg ystar x if `touse'
        return scalar b1 = _b[_cons]
        return scalar b2 = _b[x]
        reg y x if y > 0 & `touse'
        return scalar b1p = _b[_cons]
        return scalar b2p = _b[x]
        reg y x if `touse'
        return scalar b1u = _b[_cons]
        return scalar b2u = _b[x]
        tobit y x if `touse', ll(0)
        return scalar b1t = _b[_cons]
        return scalar b2t = _b[x]
        return scalar se2t = _se[x]
    }
end
import delimited using "$poe/mc_ch16_tobit.csv", clear asdouble
gen double x = 20*a
gen double ystar = -9 + x + 4*u
gen double y = (ystar > 0)*ystar
sort rep i
mcrun tobone, reps(1000) n(200) stats(b1 b2 b1p b2p b1u b2u b1t b2t se2t)
foreach v in b1 b2 b1p b2p b1u b2u b1t b2t se2t {
    summarize `v'
    file write pfile "ex16d_1_`v',mean," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
}
parity_close
