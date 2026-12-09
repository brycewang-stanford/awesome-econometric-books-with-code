* Croissant and Millo, Panel Data Econometrics with R, Chapter 7 (ch07.do).
clear all
do cm_setup.do
parity_open ch07

capture program drop pgm
program define pgm
    * pgm <id>: the coefficients of L.democracy and L.income after xtabond2
    args id
    file write pfile "`id',Ldem," %21.0g (_b[L.democracy]) "," %21.0g (_se[L.democracy]) _n
    file write pfile "`id',Linc," %21.0g (_b[L.income]) "," %21.0g (_se[L.income]) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

use "$cm/DemocracyIncome.dta", clear
xtset country year
gen Ldem = L.democracy
gen Linc = L.income
gen ddem = D.democracy
gen Lddem = L.D.democracy
gen Ldinc = L.D.income
gen L2dem = L2.democracy
gen L2inc = L2.income

* Examples 7-2, 7-3, 7-4 (lags from the whole panel, then sample == 1)
areg democracy Ldem Linc if sample == 1, absorb(year)
pex ex7_2_time
xtreg democracy Ldem Linc i.year if sample == 1, fe
file write pfile "ex7_3_twoways,Ldem," %21.0g (_b[Ldem]) "," %21.0g (_se[Ldem]) _n
file write pfile "ex7_3_twoways,Linc," %21.0g (_b[Linc]) "," %21.0g (_se[Linc]) _n
file write pfile "ex7_3_twoways,_N," %21.0g (e(N)) "," _n
ivregress 2sls ddem i.year (Lddem Ldinc = L2dem L2inc) if sample == 1, small
file write pfile "ex7_4_ahsiao,Lddem," %21.0g (_b[Lddem]) "," %21.0g (_se[Lddem]) _n
file write pfile "ex7_4_ahsiao,Ldinc," %21.0g (_b[Ldinc]) "," %21.0g (_se[Ldinc]) _n
file write pfile "ex7_4_ahsiao,_N," %21.0g (e(N)) "," _n

* Example 7-7: system GMM on the whole panel, with sp.xtabond's period
* dummies (periods 3-10 as regressors, 3-11 as instruments)
tab year, gen(yr)
xtabond2 democracy L.democracy L.income yr3-yr10, gmm(democracy, lag(2 .)) gmm(income, lag(2 2)) iv(yr3-yr11) robust twostep
pgm ex7_7_sys2
pnum ex7_9_sys2_tests ar2 e(ar2) hansen e(hansen) hansen_df e(hansen_df)

* Examples 7-5, 7-10: the book's difference GMM, lag(income, 2) as one
* IV-style instrument, lags from the whole panel
xtabond2 democracy L.democracy L.income yr* if sample == 1, gmm(democracy, lag(2 .)) iv(L2.income) iv(yr*) noleveleq robust
pgm ex7_5_pgmm_diff1
xtabond2 democracy L.democracy L.income yr* if sample == 1, gmm(democracy, lag(2 .)) iv(L2.income) iv(yr*) noleveleq robust twostep
pgm ex7_5_pgmm_diff2
pnum ex7_10_pgmm_diff2_tests ar2 e(ar2) hansen e(hansen) hansen_df e(hansen_df)

* Examples 7-5, 7-8, 7-10: difference GMM on the sample == 1 rows
keep if sample == 1
local GM gmm(democracy, lag(2 .)) gmm(income, lag(2 2)) iv(yr*) noleveleq
xtabond2 democracy L.democracy L.income yr*, `GM' robust
pgm ex7_5_diff1
xtabond2 democracy L.democracy L.income yr*, `GM' robust twostep
pgm ex7_5_diff2
pnum ex7_10_diff2_tests ar2 e(ar2) hansen e(hansen) hansen_df e(hansen_df)
xtabond2 democracy L.democracy L.income yr*, `GM' twostep
pgm ex7_8_diff2_conventional

* Examples 7-6, 7-9: every 25 years
use "$cm/DemocracyIncome25.dta", clear
xtset country year
tab year, gen(yr)
* one-step: 35 and 29 moments for 25 countries (sp.xtabond refuses the two-step)
xtabond2 democracy L.democracy L.income yr*, gmm(democracy, lag(2 .)) gmm(income, lag(2 .)) iv(yr*) noleveleq robust
pgm ex7_6_diff25
scalar h1 = e(hansen)
xtabond2 democracy L.democracy L.income yr*, gmm(democracy, lag(2 4)) gmm(income, lag(2 4)) iv(yr*) noleveleq robust
pgm ex7_6_diff25lim
scalar h2 = e(hansen)
xtabond2 democracy L.democracy L.income yr*, gmm(democracy, lag(2 .) collapse) gmm(income, lag(2 .) collapse) iv(yr*) noleveleq robust twostep
pgm ex7_6_diff25coll
scalar h3 = e(hansen)
pnum ex7_9_hansen25 all h1 lim h2 coll h3
parity_close
