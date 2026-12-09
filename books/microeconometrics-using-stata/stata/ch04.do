* Microeconometrics Using Stata (2nd ed.), Chapter 4: linear regression
* extensions -- Stata reference run of mus204regext.do.
clear all
do mus_setup.do
parity_open ch04
global x "suppins phylim actlim totchr age female income"

* 4.2  Prediction in levels and from a log model (retransformation)
use "$mus/mus203mepsmedexp", clear
keep if totexp > 0
regress totexp $x, vce(robust)
pex sec4_2_levels
predict yhatlevels
qui regress ltotexp $x, vce(robust)
qui predict lyhat
generate yhatwrong = exp(lyhat)
generate yhatnormal = exp(lyhat)*exp(0.5*e(rmse)^2)
qui predict uhat, residual
generate expuhat = exp(uhat)
qui summarize expuhat
generate yhatduan = r(mean)*exp(lyhat)
psum sec4_2_pred totexp yhatwrong yhatnormal yhatduan yhatlevels

* 4.3  Treatment effects by prediction; regression adjustment
qui regress totexp $x, vce(robust)
qui regress totexp i.suppins phylim actlim totchr age female income, vce(robust)
margins, dydx(suppins)
pmg sec4_3_me
qui regress totexp phylim actlim totchr age female income if suppins==0
qui predict yhatmodel0
qui regress totexp phylim actlim totchr age female income if suppins==1
qui predict yhatmodel1
generate treateffectra = yhatmodel1 - yhatmodel0
summarize treateffectra
psc sec4_3_ra r(mean)
qui regress totexp $x
predict yhatstdp, stdp
predict yhatstdf, stdf
psum sec4_3_se yhatstdp yhatstdf

* 4.4  In-sample and out-of-sample prediction (simulated, draws from mus_data.py)
import delimited using "$mus/sim_ch04_predict.csv", clear asdouble
replace u = 3*u
replace x = 10 + 4*x
generate y = 1 + x + u
qui regress y x if _n < 91
qui predict yhatos if _n > 90
qui regress y x
qui predict yhatis if _n > 90
qui generate ferroros = y - yhatos
replace z = 10 + 4*z
generate ynew = 1 + x + z + u
qui regress ynew x if _n < 91
qui predict ynewhatos if _n > 90
qui regress ynew x
qui predict ynewhatis if _n > 90
qui generate ferrornewos = ynew - ynewhatos if _n > 90
keep if _n > 90
psum sec4_4_pred y yhatis yhatos ferroros ynew ynewhatis ynewhatos ferrornewos

* 4.5  Predictive margins
use "$mus/mus203mepsmedexp", clear
regress totexp i.suppins i.phylim i.actlim c.totchr c.age i.female c.income c.age#c.age i.female#c.income, vce(robust)
pex sec4_5
margins
pmg sec4_5_mean
margins female
pmg sec4_5_female
margins female, atmeans
pmg sec4_5_female_atmeans
margins female, at(suppins=1 phylim=1 actlim=1 totchr=2 age=70 income=50)
pmg sec4_5_female_at
margins, at(age=(65(10)85))
pmg sec4_5_age
forvalues f = 0/1 {
    margins if female == `f', at(age=(65(5)90))
    pmg sec4_5_age_f`f'
}
margins, at(income=(10(10)30))
pmg sec4_5_income
margins female, pwcompare
matrix B = r(b_vs)
matrix V = r(V_vs)
psc sec4_5_pw B[1,1]
psc sec4_5_pw_se sqrt(V[1,1])

* 4.6  Marginal effects
margins, dydx(suppins phylim actlim totchr age female income)
pmg sec4_6_ame
generate meage = _b[age] + 2*_b[c.age#c.age]*age
generate mefemale = _b[1.female] + _b[1.female#c.income]*income
generate meincome = _b[income] + _b[1.female#c.income]*female
psum sec4_6_me meage mefemale meincome
margins, dydx(suppins phylim actlim totchr age female income) atmeans
pmg sec4_6_mem
margins, dydx(suppins phylim actlim totchr age female income) at(suppins=1 phylim=1 actlim=1 totchr=2 age=70 female=1 income=20)
pmg sec4_6_mer
margins, eyex(income)
pmg sec4_6_eyex_avg
margins, eyex(income) at(suppins=1 phylim=1 actlim=1 totchr=2 age=70 female=1 income=20)
pmg sec4_6_eyex_at
margins, eyex(income) atmeans
pmg sec4_6_eyex_atmeans
margins, dyex(totchr age income) at(suppins=1 phylim=1 actlim=1 totchr=2 age=70 female=1 income=20)
pmg sec4_6_dyex_at
margins, eydx(totchr age income) at(suppins=1 phylim=1 actlim=1 totchr=2 age=70 female=1 income=20)
pmg sec4_6_eydx_at

* 4.7  The Oaxaca-Blinder decomposition (physicians' earnings)
use "$mus/mus204mabeldecomp", clear
ttest logyearn, by(female) unequal
psc sec4_7_ttest r(t)
global xlist1 yhrs expr exprsq fellow pgradoth pracsize childu5 visa
regress logyearn $xlist1 if female==0, vce(robust)
pex sec4_7_male
regress logyearn $xlist1 if female==1, vce(robust)
pex sec4_7_female
qui regress logyearn $xlist1 if female==0
estimates store MALE
qui regress logyearn $xlist1 if female==1
estimates store FEMALE
suest MALE FEMALE
test _b[MALE_mean:yhrs] = _b[FEMALE_mean:yhrs]
psc sec4_7_suest r(chi2)
oaxaca logyearn $xlist1, by(female) vce(robust)
pex sec4_7_oaxaca, eq(overall)

* 4.8  Difference in differences (NSW and PSID)
use "$mus/mus204nswpsid", clear
generate badiff = re78 - re75
summarize badiff if treat==1
psc sec4_8_badiff r(mean)
regress re78 treat, vce(robust)
pex sec4_8_diff
generate id = _n
generate earns1 = re75
generate earns2 = re78
qui reshape long earns, i(id) j(year)
generate dpost = (year==2)
rename treat dtreat
qui generate dpostbydtreat = dpost*dtreat
regress earns dpost dtreat dpostbydtreat, vce(cluster id)
pex sec4_8_did
regress earns dpost dtreat dpostbydtreat age educ nodegree black hisp marr ///
    u74 u75 re74 agesq educsq re74sq re75sq u74black u74hisp, vce(cluster id)
pex sec4_8_did_x
xtset id year
xtdidregress (earns) (dpostbydtreat), group(id) time(year)
psc sec4_8_xtdid _b[r1vs0.dpostbydtreat]
psc sec4_8_xtdid_se _se[r1vs0.dpostbydtreat]
parity_close
