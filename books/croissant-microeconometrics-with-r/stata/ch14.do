* Croissant, Microeconometrics with R, Chapter 14 (ch14.do).
clear all
do mx_setup.do
parity_open ch14

* 14.2 Toronto-Montreal: four modes available, bus and the trips by bus dropped
use "$mx/toronto_montreal.dta", clear
keep if noalt == 4
rename _case case
decode alt, gen(m)
bysort case: egen busc = max(choice * (m == "bus"))
drop if m == "bus" | busc == 1
gen time = ivt + ovt
foreach a in train air {
    gen asc_`a' = m == "`a'"
    gen income_`a' = income * asc_`a'
    gen urban_`a' = urban * asc_`a'
}
foreach a in car train air {
    gen time_`a' = time * (m == "`a'")
}
clogit choice asc_train asc_air cost freq income_train income_air time_car time_train time_air, group(case)
pex sec14_2_ml1
scalar ll1 = e(ll)
predict double p, pc1
predict double xb, xb
gen double ev = exp(xb)
bysort case: egen double iv0 = total(ev)
gen double xbn = xb + _b[time_train] * (-0.2) * time_train
gen double evn = exp(xbn)
bysort case: egen double iv1 = total(evn)
gen double pn = evn / iv1
gen double sur = -(log(iv1) - log(iv0)) / _b[cost]
foreach a in car train air {
    quietly summarize p if m == "`a'"
    scalar p_`a' = r(mean)
    quietly summarize pn if m == "`a'"
    scalar pn_`a' = r(mean)
}
bysort case: gen first = _n == 1
quietly summarize sur if first
scalar smean = r(mean)
pnum sec14_2_fitted loglik ll1 p_car p_car p_train p_train p_air p_air pnew_car pn_car pnew_train pn_train pnew_air pn_air surplus_mean smean vot_car 60*_b[time_car]/_b[cost] vot_train 60*_b[time_train]/_b[cost] vot_air 60*_b[time_air]/_b[cost]

clogit choice asc_train asc_air freq cost ivt ovt urban_train urban_air income_train income_air, group(case)
pex sec14_2_ml

* pterms with the number of choice situations as N (sp.nlogit counts households)
capture program drop ptcase
program define ptcase
    gettoken id 0 : 0
    while `"`0'"' != "" {
        gettoken name 0 : 0
        gettoken coef 0 : 0
        file write pfile "`id',`name'," %21.0g (_b[`coef']) "," %21.0g (_se[`coef']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N_case)) "," _n
end

* 14.3 telephone services: conditional and nested logit (budget is the base)
use "$mx/telephone.dta", clear
decode service, gen(s)
gen lcost = log(cost)
foreach a in extended local metro standard {
    gen asc_`a' = s == "`a'"
}
clogit choice asc_extended asc_local asc_metro asc_standard lcost, group(household)
pex sec14_3_ml_tel
clogit choice asc_extended asc_local asc_metro asc_standard cost, group(household)
scalar ll_cl = e(ll)

nlogitgen type = service(measured: budget | standard, flat: local | metro | extended)
* (tighter than the default stopping rule, which leaves the estimates short of the maximum)
nlogit choice cost || type: , base(measured) || service: , base(budget) case(household) tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
scalar ll_nl = e(ll)
local T cost cost _cons:extended extended:_cons _cons:local local:_cons _cons:metro metro:_cons _cons:standard standard:_cons
ptcase sec14_3_nl_tel `T' lambda:measured /type:measured_tau lambda:flat /type:flat_tau
constraint 1 [/type]measured_tau = [/type]flat_tau
nlogit choice cost || type: , base(measured) || service: , base(budget) case(household) constraints(1) tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
scalar ll_nlu = e(ll)
ptcase sec14_3_nl_tel_u `T' lambda /type:measured_tau
test [/type]measured_tau = 1
scalar wald = r(chi2)
pnum sec14_3_tests ll_nl ll_nl ll_nlu ll_nlu ll_cl ll_cl lr_common 2*(ll_nl-ll_nlu) lr_iia 2*(ll_nlu-ll_cl) wald_iv wald

* 14.4 Dutch railways: conditional logit without constants, attributes with a minus sign
use "$mx/dutch_railways.dta", clear
decode choice, gen(ch)
drop choice
reshape long price_ time_ change_ comfort_, i(choiceid) j(alt) string
gen chosen = ch == alt
foreach v in price time change comfort {
    gen `v' = -`v'_
}
clogit chosen price time change comfort, group(choiceid)
pex sec14_4_train_ml
pnum sec14_4_wtp time _b[time]/_b[price] change _b[change]/_b[price] comfort _b[comfort]/_b[price]

parity_close
