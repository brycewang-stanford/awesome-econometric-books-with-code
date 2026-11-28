* Wooldridge, Introductory Econometrics (7e), Chapter 8 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch08.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch08

* Example 8.1
bcuse wage1, clear nodesc
gen marrmale = married * (1 - female)
gen marrfem  = married * female
gen singfem  = (1 - married) * female
regress lwage marrmale marrfem singfem educ exper expersq tenure tenursq
pex ex8_1
regress lwage marrmale marrfem singfem educ exper expersq tenure tenursq, robust
pex ex8_1_robust

* Example 8.2
bcuse gpa3, clear nodesc
keep if spring == 1
regress cumgpa sat hsperc tothrs female black white
pex ex8_2
test black white
psc ex8_2_f_usual r(F)
regress cumgpa sat hsperc tothrs female black white, robust
pex ex8_2_robust
test black white
psc ex8_2_f_robust r(F)

* Example 8.3: usual and robust LM tests for avgsen, avgsensq
bcuse crime1, clear nodesc
gen avgsensq = avgsen^2
regress narr86 pcnv avgsen avgsensq ptime86 qemp86 inc86 black hispan
pex ex8_3_full
regress narr86 pcnv avgsen avgsensq ptime86 qemp86 inc86 black hispan, vce(robust)
pex ex8_3_full_robust
regress narr86 pcnv ptime86 qemp86 inc86 black hispan
predict utilde, residuals
regress utilde pcnv ptime86 qemp86 inc86 black hispan avgsen avgsensq
psc ex8_3_lm_usual e(N)*e(r2)
regress avgsen pcnv ptime86 qemp86 inc86 black hispan
predict r1, residuals
regress avgsensq pcnv ptime86 qemp86 inc86 black hispan
predict r2, residuals
gen ur1 = utilde * r1
gen ur2 = utilde * r2
gen one = 1
regress one ur1 ur2, noconstant
psc ex8_3_lm_robust e(N)-e(rss)

* Example 8.4: Breusch-Pagan test (textbook form: all regressors)
bcuse hprice1, clear nodesc
regress price lotsize sqrft bdrms
pex ex8_4
estat hettest, rhs iid
psc ex8_4_bp_lm r(chi2)
estat hettest, rhs fstat
psc ex8_4_bp_f r(F)
regress lprice llotsize lsqrft bdrms
pex ex8_4_log
estat hettest, rhs iid
psc ex8_4_log_bp_lm r(chi2)

* Example 8.5: special form of the White test
predict lyhat, xb
gen lyhatsq = lyhat^2
estat hettest lyhat lyhatsq, iid
psc ex8_5_white r(chi2)

* Example 8.6: WLS, single-person households
bcuse 401ksubs, clear nodesc
keep if fsize == 1
gen age25sq = (age - 25)^2
regress nettfa inc, robust
pex ex8_6_ols1
regress nettfa inc [aw = 1/inc]
pex ex8_6_wls1
regress nettfa inc age25sq male e401k, robust
pex ex8_6_ols2
regress nettfa inc age25sq male e401k [aw = 1/inc]
pex ex8_6_wls2
regress nettfa inc age25sq male e401k [aw = 1/inc], robust
pex ex8_6_wls2_robust

* Example 8.7: FGLS, demand for cigarettes
bcuse smoke, clear nodesc
regress cigs lincome lcigpric educ age agesq restaurn
pex ex8_7_ols
estat hettest, rhs iid
psc ex8_7_bp_lm r(chi2)
predict u, residuals
gen logu2 = log(u^2)
regress logu2 lincome lcigpric educ age agesq restaurn
predict g, xb
gen h = exp(g)
regress cigs lincome lcigpric educ age agesq restaurn [aw = 1/h]
pex ex8_7_fgls

* Example 8.8: linear probability model
bcuse mroz, clear nodesc
regress inlf nwifeinc educ exper expersq age kidslt6 kidsge6
pex ex8_8
regress inlf nwifeinc educ exper expersq age kidslt6 kidsge6, robust
pex ex8_8_robust

* Example 8.9: WLS for the linear probability model
bcuse gpa1, clear nodesc
gen parcoll = (fathcoll == 1 | mothcoll == 1)
regress PC hsGPA ACT parcoll
pex ex8_9_ols
predict yhat, xb
gen h = yhat * (1 - yhat)
regress PC hsGPA ACT parcoll [aw = 1/h]
pex ex8_9_wls

parity_close
