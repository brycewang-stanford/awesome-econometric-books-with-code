* Long and Freese (2014), Chapter 7 -- ordinal outcomes (rm3ch7-ordinal.do).
* Results are named sec7_<section>_<what>. mchange tables are exported cell by
* cell (pmx: rows = changes, columns = outcomes); mtable through -margins-.
clear all
do lf_setup.do
parity_open ch07

capture program drop pfito
program define pfito
    args id
    quietly fitstat
    pnum `id' ll r(ll) ll_0 r(ll_0) lrx2 r(lrx2) r2_mf r(r2_mf) r2_mfadj r(r2_mfadj) ///
        r2_ml r(r2_ml) r2_cu r(r2_cu) r2_mz r(r2_mz) r2_ct r(r2_ct) r2_ctadj r(r2_ctadj) ///
        aic r(aic) bic r(bic) Vystar r(Vystar)
end

* 7.2 logit and ologit with a binary outcome
use "$lf/binlfp4", clear
logit lfp c.k5 c.k618 i.agecat i.wc i.hc c.lwg c.inc, nolog
pex sec7_2_logit
ologit lfp c.k5 c.k618 i.agecat i.wc i.hc c.lwg c.inc, nolog
pex sec7_2_ologit
pcut sec7_2_ologit_cut

* 7.3 ordered logit and probit
use "$lf/gssclass4", clear
tab class
ologit class i.female i.white i.year i.educ c.age##c.age income, nolog
pex sec7_3_ologit
pcut sec7_3_ologit_cuts
oprobit class i.female i.white i.year i.educ c.age##c.age income, nolog
pex sec7_3_oprobit
pcut sec7_3_oprobit_cuts
* perfect prediction: every college graduate in the upper class
gen college = (educ == 3 & class == 4)
tab class college
ologit class i.female i.white i.year i.college c.age##c.age income, nolog
* the coefficient of college has no finite estimate (this run stops at 35.5, s.e.
* 731,118): the identified coefficients and the log likelihood are exported
foreach t in 1.female 1.white 2.year 3.year age c.age#c.age income {
    file write pfile "sec7_3_college,`t'," %21.0g (_b[`t']) "," %21.0g (_se[`t']) _n
}
file write pfile "sec7_3_college,_N," %21.0g (e(N)) "," _n
pnum sec7_3_college_ll ll e(ll)

* 7.4 hypothesis testing
ologit class i.female i.white i.year i.educ c.age##c.age income, nolog
test 1.white
ptest sec7_4_white
estimates store fullmodel
ologit class i.female i.year i.educ c.age##c.age income, nolog
estimates store dropwhite
lrtest fullmodel dropwhite
pnum sec7_4_lr_white stat r(chi2) df r(df) p r(p)
estimates restore fullmodel
test 1.white 1.female age c.age#c.age
ptest sec7_4_demog
ologit class i.year i.educ income, nolog
estimates store dropdemog
lrtest fullmodel dropdemog
pnum sec7_4_lr_demog stat r(chi2) df r(df) p r(p)
estimates restore fullmodel
testparm i.educ
ptest sec7_4_educ

* 7.5 measures of fit
ologit class i.female i.white i.year i.educ age income, nolog
pfito sec7_5_fit_linage
ologit class i.female i.white i.year i.educ c.age##c.age income, nolog
pfito sec7_5_fit_quadage

* 7.6 the parallel regression assumption
ologit class i.female i.white i.year i.educ c.age##c.age income, nolog
lincom 0 - _b[/cut1]
plc sec7_6_intercept
lincom _b[/cut2] - _b[/cut1]
plc sec7_6_cut2
lincom _b[/cut3] - _b[/cut1]
plc sec7_6_cut3
brant, detail
matrix B = r(ivtests)
pcol sec7_6_brant B 1
psc sec7_6_brant_all r(chi2)

* 7.7 interpretation: listcoef
ologit class i.female i.white i.year i.educ c.age##c.age income, nolog
listcoef, std help
pcol sec7_7_bstdx r(table) 4
pcol sec7_7_bstdy r(table) 5
pcol sec7_7_bstdxy r(table) 6
listcoef, help
pcol sec7_7_or r(table) 4
pcol sec7_7_or_sdx r(table) 5

* 7.8 predicted probabilities
predict prlower prworking prmiddle prupper
foreach v in prlower prworking prmiddle prupper {
    quietly summarize `v'
    pnum sec7_8_`v' mean r(mean) sd r(sd) min r(min) max r(max)
}

* 7.9 marginal effects
mchange income, amount(marginal) stat(change se)
matlist r(table)
pmx sec7_9_income_marg r(table)
mchange income, brief stat(change se)
pmx sec7_9_income r(table)
mchange income, delta(25) amount(delta) brief stat(change se)
pmx sec7_9_income_d25 r(table)
mchange income, amount(range) brief stat(change se)
pmx sec7_9_income_range r(table)
mchange income, amount(range) trim(5) brief stat(change se)
pmx sec7_9_income_trim r(table)
mchange, amount(sd) brief stat(change se)
pmx sec7_9_all_sd r(table)
mchange female white, brief stat(change se)
pmx sec7_9_female_white r(table)
mchange educ year, brief stat(change se)
pmx sec7_9_educ_year r(table)

* 7.10 ideal types
margins, at(female=0 white=0 year=3 educ=1 age=25 income=30)
pmg sec7_10_ideal1
margins, at(female=0 white=0 year=3 educ=1 age=25 income=30) ///
    at(female=1 white=1 year=3 educ=3 age=60 income=150)
pmg sec7_10_ideal12
estimates store olm
forvalues iout = 1/4 {
    quietly margins, predict(outcome(`iout')) post ///
        at(female=0 white=0 year=3 educ=1 age=25 income=30) ///
        at(female=1 white=1 year=3 educ=3 age=60 income=150)
    lincom _b[1._at] - _b[2._at]
    plc sec7_10_diff`iout'
    estimates restore olm
}

* 7.11 tables of predictions
margins, at(year=(1 2 3)) atmeans
pmg sec7_11_year
margins, at(year=(1 2 3) white=(0 1)) atmeans
pmg sec7_11_year_white
margins, over(year white) atmeans
pmg sec7_11_over_year_white

* 7.12 plots of predictions
mgen, at(income=(0(25)250)) stub(CL_) atmeans
quietly margins, at(income=(0(25)250)) atmeans
pmg sec7_12_income
mchange income, atmeans amount(marginal) stat(change se)
pmx sec7_12_marg_atmeans r(table)
mchange income, at(income=250) atmeans amount(marginal) stat(change se)
pmx sec7_12_marg_250 r(table)

* 7.13 partyid: changes in the effect of income
use "$lf/partyid4", clear
ologit partystrong age income i.black i.female i.educ, nolog
pex sec7_13_party
pcut sec7_13_party_cuts
quietly margins, at(income=(0(20)200)) atmeans
pmg sec7_13_party_income
foreach i in 0 68 200 {
    mchange income, at(income=`i') atmeans amount(sd) stat(change) brief
    pmx sec7_13_sd_at`i' r(table)
}

* 7.14 the generalized ordered logit
use "$lf/gssclass4", clear
gen year1996 = (year==2) if year < .
gen year2012 = (year==3) if year < .
gen educ_hs = (educ==2) if educ < .
gen educ_col = (educ==3) if educ < .
gen agesq = age*age if age < .
gologit2 class female white year1996 year2012 educ_hs educ_col ///
    age agesq income, nolog
pall sec7_14_gologit
estimates store golm
margins, at(female=0 white=0 year1996=0 year2012=1 educ_hs=0 educ_col=0 ///
    age=25 agesq=625 income=30) ///
    at(female=1 white=1 year1996=0 year2012=1 educ_hs=0 educ_col=1 ///
    age=60 agesq=3600 income=150)
pmg sec7_14_ideal12
summarize age
local mnagesq = r(mean)*r(mean)
mchange white, amount(binary) at(agesq=`mnagesq') atmeans stat(change se)
pmx sec7_14_white r(table)
mchange year1996, amount(binary) at(year2012=0 agesq=2039) atmeans stat(change se)
pmx sec7_14_y1996 r(table)
mchange year2012, amount(binary) at(year1996=0 agesq=2039) atmeans stat(change se)
pmx sec7_14_y2012 r(table)
forvalues iout = 1/4 {
    quietly margins, atmeans post predict(outcome(`iout')) ///
        at(year1996=1 year2012=0 agesq=2039) ///
        at(year1996=0 year2012=1 agesq=2039)
    lincom _b[1._at] - _b[2._at]
    plc sec7_14_ydiff`iout'
    estimates restore golm
}

parity_close
