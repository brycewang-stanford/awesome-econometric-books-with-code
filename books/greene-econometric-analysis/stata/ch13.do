* Greene, Econometric Analysis (8th ed.), Chapter 13 (ch13.do).
clear all
do gr_setup.do
parity_open ch13

* 13.1 Dahlberg-Johansson, Arellano-Bond
grload F13.1
xtset id YEAR
forvalues k = 1/3 {
    generate double REV`k' = L`k'.REVENUE
    generate double GRA`k' = L`k'.GRANTS
}
xtabond EXPEND REV1 REV2 REV3 GRA1 GRA2 GRA3, lags(3) noconstant
pex sec13_1_onestep
estat sargan
local sargan = e(sargan)
xtabond EXPEND REV1 REV2 REV3 GRA1 GRA2 GRA3, lags(3) noconstant vce(robust)
pex sec13_1_robust
xtabond EXPEND REV1 REV2 REV3 GRA1 GRA2 GRA3, lags(3) noconstant twostep vce(robust)
pex sec13_1_twostep
estat abond
matrix A = r(arm)
pnum sec13_1_tests sargan `sargan' ar1 A[1,2] ar2 A[2,2]

* 13.2 GMM labour supply
grload F8.1
generate id = ceil(_n/7)
generate t = _n - 7*(id-1)
keep if t == 7
ivregress gmm WKS ED UNION FEM (LWAGE = IND SMSA SOUTH), small
pex sec13_2

parity_close
