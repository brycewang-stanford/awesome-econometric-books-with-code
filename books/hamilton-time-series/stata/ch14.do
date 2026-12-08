* Hamilton, Time Series Analysis, Chapter 14 (RcompHam94 p410.R): GMM.
* The draws are written by ch14_gmm.py to <cache>/sim/p410.csv.
clear all
do ham_setup.do
parity_open ch14

import delimited using "$sim/p410.csv", clear asdouble

* ML of nu, sandwich standard errors
mlexp (lngamma(({nu}+1)/2) - lngamma({nu}/2) - .5*ln(_pi*{nu}) - ({nu}+1)/2*ln(1+y^2/{nu})), ///
    from(nu 10) vce(robust)
pall ex14_410_ml

* method of moments [14.1.5]
generate double y2 = y^2
summarize y2, meanonly
psc ex14_410_mom 2*r(mean)/(r(mean)-1)

* two-step GMM with the second and fourth moments (tight tolerances: the
* default ones stop the second step short of the minimum, by 1e-4 in nu)
gmm (y^2 - {nu}/({nu}-2)) (y^4 - 3*{nu}^2/(({nu}-2)*({nu}-4))), twostep winitial(identity) from(nu 10) conv_ptol(1e-12) conv_vtol(1e-14)
pall ex14_410_gmm
psc ex14_410_gmm_J e(J)

* the symmetric gamma sample: mu = sigma = k, skewness 2/sqrt(k), excess kurtosis 6/k
gmm (yg^2 - {k} - {k}^2) ///
    (yg^4 - (6/{k}*{k}^2+3) - 4*(2/sqrt({k})*{k}^1.5)*{k} - 6*{k}*{k}^2 - {k}^4), ///
    twostep winitial(identity) from(k 10) conv_ptol(1e-12) conv_vtol(1e-14)
pall ex14_410_gamma

parity_close
