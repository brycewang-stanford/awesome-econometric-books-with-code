* Long and Freese (2014), Chapter 8 -- nominal outcomes (rm3ch8-nominal.do).
* Results are named sec8_<section>_<what>. pall exports every equation of
* e(b) (base equation and base levels skipped); mchange through pmx.
clear all
do lf_setup.do
parity_open ch08

* 8.2 the multinomial logit model
use "$lf/partyid4", clear
tabulate party, miss
mlogit party age income i.black i.female i.educ, base(5) nolog
pall sec8_2_mlogit
estimates store full_model

* 8.4 hypothesis tests
local vars age income i.black i.female i.educ
foreach v in age income black female educ {
    local drop = cond("`v'"=="age" | "`v'"=="income", "`v'", "i.`v'")
    local rest : list vars - drop
    quietly mlogit party `rest', base(5) nolog
    estimates store drop_`v'
    lrtest full_model drop_`v'
    pnum sec8_4_lr_`v' stat r(chi2) df r(df) p r(p)
}
mlogit party i.black i.female i.educ, base(5) nolog
estimates store drop_ageinc
lrtest full_model drop_ageinc
pnum sec8_4_lr_ageinc stat r(chi2) df r(df) p r(p)
estimates restore full_model
test 1.female
ptest sec8_4_wald_female
test age
ptest sec8_4_wald_age
test income
ptest sec8_4_wald_income
test 1.black
ptest sec8_4_wald_black
test 2.educ 3.educ
ptest sec8_4_wald_educ
* can two outcomes be combined (Wald): every coefficient but the constant
mlogtest, combine
local labs StrDem Dem Indep Rep StrRep
forvalues i = 1/4 {
    forvalues j = `=`i'+1'/5 {
        local a : word `i' of `labs'
        local b : word `j' of `labs'
        if `j' == 5 quietly test [`a']
        else quietly test [`a'=`b']
        ptest sec8_4_combine_`i'`j'
    }
}

* 8.5 predicted probabilities: mlogit and ologit
quietly mlogit party age income i.black i.female i.educ, base(5)
predict mnlmSD mnlmD mnlmI mnlmR mnlmSR
quietly ologit party age income i.black i.female i.educ
pex sec8_5_ologit
pcut sec8_5_ologit_cuts
predict olmSD olmD olmI olmR olmSR
foreach v in mnlmSD mnlmD mnlmI mnlmR mnlmSR olmSD olmD olmI olmR olmSR {
    quietly summarize `v'
    pnum sec8_5_`v' mean r(mean) sd r(sd) min r(min) max r(max)
}
pwcorr olmI mnlmI
psc sec8_5_corr_indep r(rho)

* 8.6 marginal effects and predictions
quietly mlogit party age income i.black i.female i.educ, base(5)
estimates store mymodel
mchange, amount(sd) brief stat(change se)
pmx sec8_6_mchange_sd r(table)
margins, atmeans at(black=0 female=1) at(black=1 female=1) ///
    at(black=0 female=0) at(black=1 female=0)
pmg sec8_6_race_sex
mchange black, at(female=1) atmeans brief stat(change se)
pmx sec8_6_black_women r(table)
mchange black, at(female=0) atmeans brief stat(change se)
pmx sec8_6_black_men r(table)
forvalues iout = 1/5 {
    quietly margins, predict(outcome(`iout')) post atmeans ///
        at(black=0 female=1) at(black=1 female=1) ///
        at(black=0 female=0) at(black=1 female=0)
    lincom (_b[2._at] - _b[1._at]) - (_b[4._at] - _b[3._at])
    plc sec8_6_second_diff`iout'
    estimates restore mymodel
}
margins, over(female black) atmeans
pmg sec8_6_local_means
mgen, atmeans at(income=(0(10)100)) stub(mnlmI) replace
quietly margins, atmeans at(income=(0(10)100))
pmg sec8_6_mgen_income
quietly ologit party age income i.black i.female i.educ
quietly margins, atmeans at(age=(20(5)85))
pmg sec8_6_ologit_age

* 8.9 alternative-specific conditional logit
use "$lf/travel4", clear
asclogit choice time, alt(mode) case(id) nolog
pall sec8_9_asclogit
asclogit choice time, alt(mode) case(id) casevars(hinc psize) nolog
pall sec8_9_asclogit_cv
* the multinomial logit as an alternative-specific model
use "$lf/partyid4", clear
mlogit party age income i.black i.female i.educ, base(1) nolog
pall sec8_9_mlogit_base1
gen hsonly = (educ==2) if educ < .
gen college = (educ==3) if educ < .
expand 5
bysort caseid: gen partyalt = _n
gen choice = (party==partyalt) if partyalt < .
asclogit choice, case(caseid) alternatives(partyalt) ///
    casevars(age income black female hsonly college) nolog
pall sec8_9_asclogit_party

* 8.10 multinomial probit
use "$lf/binlfp4", clear
probit lfp k5 k618 age i.wc i.hc lwg inc, nolog
pex sec8_10_probit
mprobit lfp k5 k618 age i.wc i.hc lwg inc, nolog baseoutcome(0)
pall sec8_10_mprobit_bin
mprobit lfp k5 k618 age i.wc i.hc lwg inc, nolog base(0) probitparam
pall sec8_10_mprobit_bin_pp
use "$lf/partyid4", clear
mprobit party age income i.black i.female i.educ, base(1) nolog
pall sec8_10_mprobit_party
psc sec8_10_mprobit_party_ll e(ll)
use "$lf/travel4", clear
* asmprobit simulates the choice probabilities. 40,000 points instead of its default:
* the simulated likelihood then settles on the exact one (see the check in the script)
asmprobit choice time, case(id) alternatives(mode) casevars(hinc psize) ///
    correlation(independent) stddev(homoskedastic) nolog intpoints(40000)
pall sec8_10_asmprobit_ind
psc sec8_10_asmprobit_ind_ll e(ll)
* the default: unstructured correlation, heteroskedastic standard deviations
asmprobit choice time, case(id) alternatives(mode) casevars(hinc psize) nolog intpoints(40000)
pall sec8_10_asmprobit
psc sec8_10_asmprobit_ll e(ll)

parity_close
