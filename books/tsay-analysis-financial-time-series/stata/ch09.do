* Tsay, Analysis of Financial Time Series, 3rd ed., Chapter 9 (ch09.do).
clear all
do af_setup.do
parity_open ch09

* 9.2 single-factor market model (Table 9.1)
import delimited using "$csv/m-fac9003.csv", clear asdouble
foreach s in aa age cat f fdx gm hpq kmb mel nyt pg trb txn {
    regress `s' sp5
    pex sec9_2_mkt_`s'
}

* 9.4 principal components of the five stock returns; 9.5 factor analysis
import delimited using "$csv/m-5clog-9008.csv", clear asdouble
pca ibm hpq intc jpm bac, covariance
ppca sec9_4_pca_cov
pca ibm hpq intc jpm bac
ppca sec9_4_pca_cor
factor ibm hpq intc jpm bac, ml factors(2) tolerance(1e-10) ltolerance(1e-12)
pfactor sec9_5_factor_stocks

* bond excess returns
import delimited using "$csv/m-bnd.csv", clear asdouble
* the default mineigen(1e-5) would drop the fifth component (eigenvalue 7e-6)
pca v30yrs v20yrs v10yrs v5yrs v1yr, covariance components(5) mineigen(0)
ppca sec9_4_bnd_pca_cov
pca v30yrs v20yrs v10yrs v5yrs v1yr
ppca sec9_4_bnd_pca_cor
factor v30yrs v20yrs v10yrs v5yrs v1yr, ml factors(2) tolerance(1e-10) ltolerance(1e-12)
pfactor sec9_5_factor_bonds

parity_close
