* Greene, Econometric Analysis (8th ed.), Chapter 7 (ch07.do).
clear all
do gr_setup.do
parity_open ch07

* 7.1 nonlinear consumption function
grload F5.2
regress REALCONS REALDPI
local a0 = _b[_cons]
local b0 = _b[REALDPI]
nl (REALCONS = {a} + {b}*REALDPI^{g}), initial(a `a0' b `b0' g 1)
pall sec7_1

* 7.2 Box-Cox
boxcox REALCONS REALDPI
pnum sec7_2 lam _b[theta:_cons] loglik e(ll)

* 7.3 CES and Cobb-Douglas, transportation equipment
grload F7.2
generate double lnv = ln(VALUEADD/NFIRM)
generate double k = CAPITAL/NFIRM
generate double l = LABOR/NFIRM
generate double lnk = ln(k)
generate double lnl = ln(l)
regress lnv lnk lnl
pex sec7_3_cd
nl (lnv = {b0} + ({nu}/{rho})*ln({d}*k^{rho} + (1-{d})*l^{rho})), initial(b0 1 nu 1 rho -0.5 d 0.5)
pall sec7_3_ces
* Zellner and Revankar's generalized production function by ML:
* ln y + theta*y = b1 + b2 ln k + b3 ln l + e, with the Jacobian 1/y + theta;
* start: theta = 0, the Cobb-Douglas OLS fit, ln sigma = 0
generate double y = VALUEADD/NFIRM
quietly regress lnv lnk lnl
matrix s = e(b)
mlexp (ln(1/y + {theta=0}) - 0.5*ln(2*_pi) - {lnsigma=0} ///
    - 0.5*((ln(y) + {theta}*y - {b1=`=s[1,3]'} - {b2=`=s[1,1]'}*lnk - {b3=`=s[1,2]'}*lnl)/exp({lnsigma}))^2), ///
    tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-9)
pall sec7_3_zr

* 7.4 exponential regression for income, 1988
grload F7.1
keep if YEAR == 1988 & HHNINC > 0
generate double lny = ln(HHNINC)
regress lny AGE EDUC FEMALE HHKIDS
matrix s = e(b)
nl (HHNINC = exp({b0} + {b1}*AGE + {b2}*EDUC + {b3}*FEMALE + {b4}*HHKIDS)), ///
    initial(b0 `=s[1,5]' b1 `=s[1,1]' b2 `=s[1,2]' b3 `=s[1,3]' b4 `=s[1,4]')
pall sec7_4

* 7.5 quantile regressions of credit card spending
grload F7.3
keep if !missing(SPENDING)
generate double lninc = ln(INCOME)
foreach q in 10 25 50 75 90 {
    qreg LOGSPEND lninc AGE ADEPCNT OWNRENT, quantile(.`q')
    pex sec7_5_q`q'
}
regress LOGSPEND lninc AGE ADEPCNT OWNRENT
pex sec7_5_ols

* 7.6 kernel density and local linear regression
generate double g = .
replace g = 7 in 1
replace g = 7.5 in 2
replace g = 8 in 3
replace g = 8.5 in 4
kdensity lninc, at(g) generate(fk) kernel(gaussian) bwidth(.2) nograph
pnum sec7_6_kdens at1 fk[1] at2 fk[2] at3 fk[3] at4 fk[4]
lpoly LOGSPEND lninc, at(g) generate(fl) kernel(epan2) bwidth(.3) degree(1) nograph
pnum sec7_6_lpoly at1 fl[1] at2 fl[2] at3 fl[3] at4 fl[4]

parity_close
