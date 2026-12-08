* Greene, Econometric Analysis (8th ed.), Chapter 8 (ch08.do).
clear all
do gr_setup.do
parity_open ch08

* 8.1 labour supply, Cornwell-Rupert 1982
grload F8.1
generate id = ceil(_n/7)
generate t = _n - 7*(id-1)
keep if t == 7
regress WKS LWAGE ED UNION FEM
pex sec8_1_ols
ivregress 2sls WKS ED UNION FEM (LWAGE = IND SMSA), small
pex sec8_1_iv

* 8.2 tests
estat endogenous
local durbin = r(durbin)
local wu = r(wu)
estat overid
local sargan = r(sargan)
local basmann = r(basmann)
estat firststage
matrix fs = r(singleresults)
pnum sec8_2 durbin `durbin' wu_hausman `wu' sargan `sargan' basmann `basmann' first_F fs[1,4]

* 8.3 LIML
ivregress liml WKS ED UNION FEM (LWAGE = IND SMSA), small
pex sec8_3

* 8.4 Mroz
grload F5.1
keep if LFP == 1
generate double lnw = ln(WW)
generate double AX2 = AX^2
regress lnw WE AX AX2
pex sec8_4_ols
ivregress 2sls lnw AX AX2 (WE = WMED WFED), small
pex sec8_4_iv
estat endogenous
local durbin = r(durbin)
local wu = r(wu)
estat overid
pnum sec8_4_tests durbin `durbin' wu_hausman `wu' sargan r(sargan)

* 8.5 Koop-Tobias
grload F3.2
regress LOGWAGE EDUC POTEXPER TIMETRND
pex sec8_5_ols
ivregress 2sls LOGWAGE POTEXPER TIMETRND (EDUC = MOTHERED FATHERED SIBLINGS), small
pex sec8_5_iv

parity_close
