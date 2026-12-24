* Baum, IMEUS 2e, Chapter 8 -- instrumental-variables estimators (author's ch8.do).
* Numbered ex8_1, ex8_2, ... in the order of the do-file. Uses ivreg2, ivreg2h
* and ivhettest (Baum, Schaffer, Stillman; SSC).
* Uses actest (Baum, Schaffer; SSC) for the Cumby-Huizinga test. cfregress
* (Stata 19) is replaced by its two steps.
clear all
do bm_setup.do
parity_open ch08

use "$im/griliches", clear
psumm ex8_1 lw s expr tenure rns smsa iq med kww age mrt

ivregress 2sls lw s expr tenure rns smsa i.year (iq = med kww age mrt), first
pex ex8_2
estat overid
pnum ex8_2_overid sargan r(sargan) basmann r(basmann) df r(df)
regress iq s expr tenure rns smsa i.year med kww age mrt
pex ex8_2_first

ivreg2 lw s expr tenure rns smsa i.year (iq = med kww age mrt), gmm2s robust
pex ex8_3
pnum ex8_3_stats j e(j) jdf e(jdf) idstat e(idstat) widstat e(widstat) cdf e(cdf)

use "$im/phillips", clear
psumm ex8_4 cinf unem if !mi(cinf)
ivreg2 cinf (unem = l(2/3).unem), bw(3) gmm2s robust
pex ex8_5
pnum ex8_5_stats j e(j) jdf e(jdf)

use "$im/griliches", clear
ivreg2 lw s expr tenure rns smsa i.year (iq = med kww age mrt), gmm2s robust orthog(s)
pex ex8_6
pnum ex8_6_c cstat e(cstat) cstatdf e(cstatdf) j e(j)
ivreg2 lw s expr tenure rns smsa i.year (iq = med kww age mrt), gmm2s robust orthog(age mrt)
pex ex8_7
pnum ex8_7_c cstat e(cstat) cstatdf e(cstatdf) j e(j)
ivreg2 lw s expr tenure rns smsa i.year (iq = med kww), gmm2s robust
pex ex8_8
pnum ex8_8_stats j e(j) jdf e(jdf)
ivhettest, all
pnum ex8_9 ph r(ph) phnorm r(phnorm) nr2 r(nr2) bpg r(bpg) df r(df)
ivhettest, fitsq all
pnum ex8_10 ph r(ph) phnorm r(phnorm) nr2 r(nr2) bpg r(bpg) df r(df)
* (ex8_10 is therefore compared with r/ch08.R)
* ivhettest misaligns e(b) and the regressors when the model has factor
* variables (the base level of i.year); the same test with explicit dummies:
quietly ivreg2 lw s expr tenure rns smsa _Iyear_* (iq = med kww), gmm2s robust
ivhettest, fitsq all
pnum ex8_10_dummies ph r(ph) phnorm r(phnorm) nr2 r(nr2) bpg r(bpg) df r(df)

use "$wu/lutkepohl", clear
tsset
ivreg2 investment (income = L(1/2).income), robust bw(5)
pex ex8_11
pnum ex8_11_stats j e(j) jdf e(jdf)
actest, lags(8)
pnum ex8_11_ac chi2 r(chi2) df r(df)
actest, lags(8) robust bw(4) kernel(bartlett)
pnum ex8_11_ac_hac chi2 r(chi2) df r(df)

use "$im/griliches", clear
ivreg2 lw s expr tenure rns smsa i.year (iq = age mrt), ffirst redundant(mrt)
pex ex8_12
pnum ex8_12_stats sargan e(sargan) idstat e(idstat) cdf e(cdf) arf e(arf) archi2 e(archi2)
pnum ex8_12_red stat e(redstat) df e(reddf)

quietly ivreg2 lw s expr tenure rns smsa i.year (iq = med kww), small
pex ex8_13_iv
estimates store iv
quietly regress lw s expr tenure rns smsa i.year iq
pex ex8_13_ols
hausman iv ., constant sigmamore
pnum ex8_13 chi2 r(chi2) df r(df) p r(p)

ivreg2 lw s expr tenure rns smsa i.year (iq=med kww), endog(iq) small
pex ex8_14
pnum ex8_14_endog estat e(estat) df e(estatdf) p e(estatp)

use "$im/griliches", clear
ivreg2h lw expr tenure rns smsa (iq =), robust
pex ex8_15
pnum ex8_15_stats j e(j) jdf e(jdf)

ivreg2 lw expr tenure rns smsa (iq =_Iyear*), robust
pex ex8_16
pnum ex8_16_stats j e(j) jdf e(jdf)

ivreg2h lw expr tenure rns smsa (iq =_Iyear*), z(expr tenure) robust
estimates dir
foreach m in StdIV GenInst GenExtInst {
    estimates restore `m'
    pex ex8_17_`m'
    pnum ex8_17_`m'_stats j e(j) jdf e(jdf)
}

use "$im/griliches", clear
generate wage = exp(lw)
ivregress 2sls wage expr tenure rns smsa i.year (iq s = med kww age), vce(robust)
pex ex8_18

* cfregress wage expr tenure rns smsa i.year (iq = kww age) (s = med age), vce(robust)
* (Stata 19). Its point estimates: OLS with the first-stage residuals added.
quietly regress iq expr tenure rns smsa i.year kww age
predict double v_iq, residual
quietly regress s expr tenure rns smsa i.year med age
predict double v_s, residual
quietly regress wage expr tenure rns smsa i.year iq s v_iq v_s
foreach v in expr tenure rns smsa iq s v_iq v_s _cons {
    pnum ex8_19 `v' _b[`v']
}

parity_close
