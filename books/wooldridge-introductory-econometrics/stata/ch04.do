* Wooldridge, Introductory Econometrics (7e), Chapter 4 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch04.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch04

* Example 4.1
bcuse wage1, clear nodesc
regress lwage educ exper tenure
pex ex4_1
psc ex4_1_t_exper _b[exper]/_se[exper]

* Example 4.2
bcuse meap93, clear nodesc
regress math10 totcomp staff enroll
pex ex4_2a
regress math10 ltotcomp lstaff lenroll
pex ex4_2b

* Example 4.3
bcuse gpa1, clear nodesc
regress colGPA hsGPA ACT skipped
pex ex4_3

* Example 4.4
bcuse campus, clear nodesc
regress lcrime lenroll
pex ex4_4
test lenroll = 1
psc ex4_4_test r(F)

* Example 4.5
bcuse hprice2, clear nodesc
gen ldist = ln(dist)
regress lprice lnox ldist rooms stratio
pex ex4_5
test lnox = -1
psc ex4_5_test r(F)

* Example 4.6
bcuse 401k, clear nodesc
regress prate mrate age totemp
pex ex4_6

* Example 4.7
bcuse jtrain, clear nodesc
regress lscrap hrsemp lsales lemploy if year == 1987 & union == 0
pex ex4_7

* Example 4.8
bcuse rdchem, clear nodesc
regress lrd lsales profmarg
pex ex4_8
psc ex4_8_ci_lo _b[lsales]-invttail(e(df_r),0.025)*_se[lsales]
psc ex4_8_ci_hi _b[lsales]+invttail(e(df_r),0.025)*_se[lsales]

* Section 4.4: one linear combination
bcuse twoyear, clear nodesc
regress lwage jc univ exper
pex sec4_4_twoyear
lincom jc - univ
psc sec4_4_lincom r(t)
psc sec4_4_lincom_est r(estimate)
regress lwage jc totcoll exper
pex sec4_4_totcoll

* Section 4.5: exclusion restrictions
bcuse mlb1, clear nodesc
regress lsalary years gamesyr bavg hrunsyr rbisyr
pex sec4_5_ur
psc sec4_5_overall_f e(F)
scalar r2_ur = e(r2)
scalar df_ur = e(df_r)
test bavg hrunsyr rbisyr
psc sec4_5_f r(F)
regress lsalary years gamesyr
pex sec4_5_r
psc sec4_5_f_r2 ((r2_ur-e(r2))/3)/((1-r2_ur)/df_ur)

* Example 4.9
bcuse bwght, clear nodesc
regress bwght cigs parity faminc motheduc fatheduc
pex ex4_9
test motheduc fatheduc
psc ex4_9_f r(F)
regress bwght cigs parity faminc if e(sample)
pex ex4_9_r

* Example 4.10
bcuse meap93, clear nodesc
regress lsalary bensal
pex ex4_10a
regress lsalary bensal lenroll lstaff
pex ex4_10b
regress lsalary bensal lenroll lstaff droprate gradrate
pex ex4_10c
test bensal = -1
psc ex4_10_test r(F)

* Section 4.5: general linear restrictions
bcuse hprice1, clear nodesc
regress lprice lassess llotsize lsqrft bdrms
pex sec4_5_hprice
test (lassess = 1) (llotsize = 0) (lsqrft = 0) (bdrms = 0)
psc sec4_5_hprice_f r(F)

parity_close
