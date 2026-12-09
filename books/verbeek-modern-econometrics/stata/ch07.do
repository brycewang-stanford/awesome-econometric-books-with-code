* Verbeek, A Guide to Modern Econometrics, Chapter 7 (ch07.do).
clear all
do vb_setup.do
parity_open ch07

* Tables 7.2-7.3: applying for unemployment benefits
use "$dta/benefits.dta", clear
generate double agesq = age^2/10
generate double rrsq = rr^2
local xb rr rrsq age agesq tenure slack abol seasonal head married dkids dykids smsa nwhite yrdispl school12 male statemb stateur
regress y `xb'
pex ex7_2_lpm
probit y `xb'
pex ex7_2_probit
logit y `xb'
pex ex7_2_logit
predict double phat, pr
generate byte yhat = phat > 0.5
quietly count if y == 0 & yhat == 0
local n00 = r(N)
quietly count if y == 0 & yhat == 1
local n01 = r(N)
quietly count if y == 1 & yhat == 0
local n10 = r(N)
quietly count if y == 1 & yhat == 1
local n11 = r(N)
pnum ex7_3 ll e(ll) ll_0 e(ll_0) r2_p e(r2_p) n00 `n00' n01 `n01' n10 `n10' n11 `n11'

* Table 7.5: willingness to pay, ordered probit
use "$dta/wtp.dta", clear
oprobit depvar age female income
pall ex7_5
oprobit depvar
pall ex7_5_cuts

* Table 7.6: patents
use "$dta/patents.dta", clear
local xp lr91 aerosp chemist computer machines vehicles japan us
poisson p91 `xp'
pex ex7_6_poisson
poisson p91 `xp', vce(robust)
pex ex7_6_poisson_rob
nbreg p91 `xp'
pex ex7_6_nb2
file write pfile "ex7_6_nb2_lnalpha,ln_alpha_nb2," %21.0g (_b[/lnalpha]) "," %21.0g (_se[/lnalpha]) _n
nbreg p91 `xp', dispersion(constant)
pex ex7_6_nb1
file write pfile "ex7_6_nb1_lndelta,lndelta," %21.0g (_b[/lndelta]) "," %21.0g (_se[/lndelta]) _n

* Tables 7.8-7.10: alcohol and tobacco budget shares
use "$dta/tobacco.dta", clear
replace agelnx = age*lnx
replace nadlnx = nadults*lnx
local x age nadults nkids nkids2 lnx agelnx nadlnx
tobit share1 `x', ll(0)
pex ex7_9_alc
tobit share2 `x', ll(0)
pex ex7_9_tob
regress share1 `x' if share1 > 0
pex ex7_10_alc_ols
regress share2 `x' if share2 > 0
pex ex7_10_tob_ols
probit d1 `x' bluecol whitecol
pex ex7_11_alc_probit
probit d2 `x' bluecol whitecol
pex ex7_11_tob_probit
heckman share1 `x', select(d1 = `x' bluecol whitecol) twostep
pex ex7_12_alc
heckman share2 `x', select(d2 = `x' bluecol whitecol) twostep
pex ex7_12_tob

parity_close
