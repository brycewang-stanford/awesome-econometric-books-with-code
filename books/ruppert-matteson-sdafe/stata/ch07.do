* Ruppert & Matteson, SDAFE 2e, Chapter 7 (ch07.do).
* pmat writes several examples' terms in turn: one id per pmat pair.
clear all
do sd_setup.do
parity_open ch07

import delimited using "$csv/CRSPday.csv", clear asdouble case(preserve)
quietly correlate ge ibm mobil crsp, covariance
matrix C = r(C)
pmat ex7_1_crsp cov C ge ibm mobil crsp
quietly correlate ge ibm mobil crsp
matrix C = r(C)
pmat ex7_1_crsp cor C ge ibm mobil crsp

import delimited using "$csv/berndtInvest.csv", clear asdouble case(preserve)
quietly correlate CITCRP CONED CONTIL DATGEN, covariance
matrix C = r(C)
pmat ex7_2_berndt cov C CITCRP CONED CONTIL DATGEN
quietly correlate CITCRP CONED CONTIL DATGEN
matrix C = r(C)
pmat ex7_2_berndt cor C CITCRP CONED CONTIL DATGEN

parity_close
