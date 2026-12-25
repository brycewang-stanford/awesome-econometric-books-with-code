* Microeconometrics Using Stata (2nd ed.), Chapter 18: multinomial models --
* Stata reference run of mus218multinomial.do. Simulated-likelihood models
* (cmmprobit, cmmixlogit), hetoprobit and nlsur are left out.
clear all
do mus_setup.do
parity_open ch18

use "$mus/mus218hk", clear
psum sec18_3_summ income price crate dbeach dpier dprivate dcharter

* 18.4  Multinomial logit
mlogit mode income, baseoutcome(1) nolog vce(robust)
pnz sec18_4_mnl
test income
psc sec18_4_test r(chi2)
mlogit mode income, rrr baseoutcome(1) nolog vce(robust)
matrix t = r(table)
local names : colfullnames t
forvalues j = 1/`=colsof(t)' {
    local nm : word `j' of `names'
    if t[1, `j'] != 1 | t[2, `j'] < . {
        file write pfile "sec18_4_rrr,`=subinstr("`nm'", ":", "_", 1)'," %21.0g (t[1, `j']) "," %21.0g (t[2, `j']) _n
    }
}
qui mlogit mode income, baseoutcome(1) vce(robust)
predict double pmlogit1 pmlogit2 pmlogit3 pmlogit4, pr
psum sec18_4_pred pmlogit1 pmlogit2 pmlogit3 pmlogit4
margins, predict(outcome(3)) noatlegend
pmg sec18_4_margins3
margins, dydx(*) predict(outcome(3)) noatlegend
pmg sec18_4_ame3
margins, dydx(*) predict(outcome(3)) atmeans noatlegend
pmg sec18_4_mem3

* 18.5  Conditional logit (long form)
generate id = _n
reshape long d p q, i(id) j(fishmode beach pier private charter) string
cmset id fishmode
cmclogit d p q, casevars(income) basealternative(beach) nolog vce(robust)
pnz sec18_5_cl
predict double pasclogit, pr
psum sec18_5_pred pasclogit
margins, dydx(p)
pmg sec18_5_ame_p
margins, dydx(p) alternative(private)
pmg sec18_5_ame_p_private
cmclogit d, casevars(income) basealternative(beach) nolog vce(robust)
pnz sec18_5_cl_income

* 18.6  Nested logit: shore (pier, beach) and boat (private, charter)
nlogitgen type = fishmode(shore: pier | beach, boat: private | charter)
* The likelihood is very flat in tau (standard errors 88 and 123): the default rule stops
* 1e-3 short, so nlogit is continued from its own estimates with tighter tolerances
quietly nlogit d p q || type:, base(shore) || fishmode: income, case(id) notree vce(robust) nolog
matrix b0 = e(b)
nlogit d p q || type:, base(shore) || fishmode: income, case(id) notree vce(robust) nolog from(b0) ///
    tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12) iterate(100)
pnz sec18_6_nl
psc sec18_6_ll e(ll)

* 18.7  Multinomial probit (independent errors)
use "$mus/mus218hk", clear
mprobit mode income, baseoutcome(1)        // sp.mprobit has no robust vce
pnz sec18_7_mprobit

* 18.9  Ordered outcomes: health status in the RAND HIE
use "$mus/mus218rhie", clear
qui keep if year == 2
generate hlthpf = hlthp + hlthf
generate hlthe = (1 - hlthpf - hlthg)
qui generate hlthstat = 1 if hlthpf == 1
qui replace hlthstat = 2 if hlthg == 1
qui replace hlthstat = 3 if hlthe == 1
psum sec18_9_summ hlthstat age linc ndisease
ologit hlthstat age linc ndisease, nolog vce(robust)
pnz sec18_9_ologit
predict double p1ologit p2ologit p3ologit, pr
psum sec18_9_pred p1ologit p2ologit p3ologit
margins, dydx(*) predict(outcome(3)) atmeans noatlegend
pmg sec18_9_mem3
oprobit hlthstat age linc ndisease, nolog vce(robust)
pnz sec18_9_oprobit

* 18.10  Bivariate probit
qui correlate hlthe dmdu
psc sec18_10_corr r(rho)
biprobit hlthe dmdu age linc ndisease, nolog vce(robust)
pnz sec18_10_biprobit
psc sec18_10_rho e(rho)
predict double biprob1, pmarg1
predict double biprob2, pmarg2
predict double biprob11, p11
predict double biprob10, p10
psum sec18_10_pred biprob1 biprob2 biprob11 biprob10
biprobit (hlthe = age linc) (dmdu = age linc ndisease), nolog vce(robust)
pnz sec18_10_sur

parity_close
