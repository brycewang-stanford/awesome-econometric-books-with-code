clear all
set scheme stsj
set linesize 80

webuse nlsw88, clear
tw lfit wage ttl_exp || scatter wage ttl_exp, msize(tiny) legend(off) ///
ytitle("Wage") scheme(stsj)

webuse nlsw88
describe
notes

summarize

tabulate grade

replace grade = . if grade<6

summarize wage, detail
kdensity wage


generate lwage = log(wage)
label variable lwage "log(wage)"
kdensity lwage, normal legend(position(6) rows(1))


tabulate age race
table (age) (race), stat(percent,across(race)) nototal

table (married collgrad) (race), nototal

table (result) (race), stat(mean wage) stat(sd wage) stat(p50 wage) nformat(%5.2f)

regress wage ttl_exp tenure grade i.(race south smsa union)

estat summarize

estat ic

regress, beta

ereturn list

matlist e(b)'

estat vce, format(%9.6f)


estat vif


quietly regress wage ttl_exp tenure grade i.(race south smsa union)
estimates store model1
quietly regress wage ttl_exp grade age i.(race south smsa union)
estimates store model2
quietly regress wage ttl_exp tenure married i.(race south union)
estimates store model3
quietly regress wage ttl_exp grade c_city i.(race south union)
estimates store model4
estimates table model1 model2 model3 model4, stat(N r2_a rmse) ///
b(%7.3g) se(%6.3g) p(%4.3f) title("Models of wage") vsquish


etable, estimates(model1 model2 model3 model4) mstat(r2_a) mstat(rmse) ///
 column(estimates) title("Models of wage via etable")

quietly etable, estimates(model1 model2 model3 model4) mstat(r2_a) mstat(rmse) ///
 column(estimates) title("Models of wage via {\tt etable}") ///
 export(logs/ch4_etable, tableonly as(tex) replace)

regress wage ttl_exp tenure grade i.(race south smsa union)
test ttl_exp

quietly regress wage ttl_exp tenure grade i.(race south smsa union)
test ttl_exp = 0.33

quietly regress wage ttl_exp tenure grade i.(race south smsa union)
test 1.south + 1.smsa = 0.7
lincom 1.south + 1.smsa

quietly regress wage ttl_exp tenure grade i.(race south smsa union)
test grade = 10 * tenure

constraint def 1 1.south + 1.smsa = 0.7
cnsreg wage ttl_exp tenure grade i.(race south smsa union), constraints(1)

quietly regress wage ttl_exp tenure grade i.(race south smsa union)
test 2.race 3.race

quietly regress wage ttl_exp tenure grade i.(race south smsa union)
testparm i.race

quietly regress wage ttl_exp tenure grade i.(race south smsa union)
test (2.race 3.race) (grade = 10 * tenure)

quietly regress wage ttl_exp tenure grade i.(race south smsa union)
testnl _b[ttl_exp] * _b[grade] = 0.1
nlcom _b[ttl_exp] * _b[grade]

quietly regress wage ttl_exp tenure grade south smsa union
nnest hours tenure grade union
quietly regress wage ttl_exp tenure grade south smsa union
predict double wagehat, xb
label variable wagehat "Predicted wage"
twoway (scatter wagehat wage, msize(small) mcolor(black) msize(tiny)) || ///
(line wage wage if wage <., clwidth(thin)), ///
ytitle("Predicted wage") ylabel(, angle(0)) ///
xtitle("Actual wage") aspectratio(1) legend(off)


quietly regress wage ttl_exp if _n <= 100
predict double xb if e(sample)
predict double stdpred if e(sample), stdp

scalar tval = invttail(e(df_r),0.025)
generate double uplim = xb + tval * stdpred
generate double lowlim = xb - tval * stdpred

summarize ttl_exp if e(sample), meanonly
local expbar = r(mean)
label variable xb "Predicted"
label variable uplim "95% prediction interval"
label variable lowlim "95% prediction interval"


twoway (scatter wage ttl_exp if e(sample), ///
sort ms(Oh) ylabel(, angle(0)) xline(`expbar') aspectratio(0.7))  ///
(connected xb ttl_exp if e(sample), sort msize(small)) ///
(rline uplim lowlim ttl_exp if e(sample), sort), ///
ytitle(Actual and predicted wage) legend(cols(3) position(6) size(small))


webuse nlsw88, clear
quietly regress wage ttl_exp tenure grade i.(south smsa union)
margins south
margins south#union
margins, at(grade=(8 12 14 16 18))
margins smsa, at(grade=(8 12 14 16 18))
marginsplot, ytitle("Predicted wage")


regress wage i.union##c.ttl_exp tenure c.grade##c.grade i.(race south smsa)

quietly margins, at(ttl_exp=(6 9 13 15 18) grade=(8 12 14 16 18))
marginsplot, ytitle("Predicted wage")


margins, dydx(*)

margins, dydx(ttl_exp) over(union) post
test 0.union == 1.union

quietly regress wage i.union##c.ttl_exp tenure c.grade##c.grade i.(race south smsa)
margins, eyex(ttl_exp tenure grade)
margins, over(industry)


quietly regress wage i.union##c.ttl_exp tenure c.grade##c.grade i.(race south smsa)
margins, dydx(grade) over(industry union)

marginsplot, xlabel(, angle(60) labsize(small)) ///
ylabel(, angle(0) labsize(small)) ytitle(, size(small)) xtitle("") legend(size(small)) ///
ytitle("Effect on predicted wage")


marginsplot, xlabel(, angle(60) labsize(small)) by(union) ///
ylabel(, angle(0) labsize(small)) ytitle(, size(small)) xtitle("") legend(size(small))


