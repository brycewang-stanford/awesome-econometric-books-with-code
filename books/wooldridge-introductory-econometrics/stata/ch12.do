* Wooldridge, Introductory Econometrics (7e), Chapter 12 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch12.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch12

* Example 12.1: AR(1) tests in the Phillips curves
bcuse phillips, clear nodesc
tsset year
regress inf unem if year <= 1996
predict double u if e(sample), residuals
regress u L.u
pex ex12_1_static
regress D.inf unem if year <= 1996
predict double e if e(sample), residuals
regress e L.e
pex ex12_1_augmented

* Example 12.5: Prais-Winsten and Cochrane-Orcutt
prais inf unem if year <= 1996
pex ex12_5
psc ex12_5_rho e(rho)
prais inf unem if year <= 1996, corc
pex ex12_5_corc
psc ex12_5_corc_rho e(rho)

* Example 12.2: AR(1) test in the minimum wage equation
bcuse prminwge, clear nodesc
tsset year
* Recompute the stored float logs in double precision, as np.log() does.
foreach v in prepop mincov prgnp usgnp {
    recast double l`v'
    replace l`v' = ln(`v')
}
regress lprepop lmincov lprgnp lusgnp t
pex ex12_7_ols
estat durbinalt
matrix da = r(chi2)
psc ex12_2_durbinalt da[1,1]
predict double u, residuals
regress u L.u
pex ex12_2
regress u lmincov lprgnp lusgnp t L.u
pex ex12_2_durbin

* Example 12.7: Newey-West SEs and Prais-Winsten
newey lprepop lmincov lprgnp lusgnp t, lag(2)
pex ex12_7_nw
prais lprepop lmincov lprgnp lusgnp t
pex ex12_7_pw

* Example 12.3: Breusch-Godfrey test for AR(3)
bcuse barium, clear nodesc
tsset t
foreach v in chnimp chempi gas rtwex {
    recast double l`v'
    replace l`v' = ln(`v')
}
regress lchnimp lchempi lgas lrtwex befile6 affile6 afdec6
estat bgodfrey, lags(3)
matrix bg = r(chi2)
psc ex12_3_bg bg[1,1]
* F form: lagged residuals with the missing first values set to zero
predict double u, residuals
forvalues j = 1/3 {
    generate double u_`j' = cond(missing(L`j'.u), 0, L`j'.u)
}
regress u lchempi lgas lrtwex befile6 affile6 afdec6 u_1 u_2 u_3
test u_1 u_2 u_3
psc ex12_3_bg_f r(F)

* Example 12.4: Prais-Winsten in the event study
prais lchnimp lchempi lgas lrtwex befile6 affile6 afdec6
pex ex12_4
psc ex12_4_rho e(rho)

* Example 12.6: differencing the interest rate equation
bcuse intdef, clear nodesc
tsset year
regress i3 inf def
predict double u, residuals
regress u L.u
pex ex12_6_levels_ar
regress D.i3 D.inf D.def
pex ex12_6
predict double e if e(sample), residuals
regress e L.e
pex ex12_6_diff_ar

* Examples 12.8 and 12.9: heteroskedasticity and ARCH in stock returns
bcuse nyse, clear nodesc
tsset t
regress return L.return, vce(robust)
pex ex12_8_robust
regress return L.return
estat archlm, lags(1)
matrix al = r(arch)
psc ex12_9_archlm al[1,1]
predict double u if e(sample), residuals
generate double u2 = u^2
regress u2 L.return
pex ex12_8
regress u2 L.u2
pex ex12_9

parity_close
