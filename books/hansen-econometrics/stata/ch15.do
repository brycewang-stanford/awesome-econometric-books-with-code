* Hansen, Econometrics, Chapter 15: multivariate time series -- Stata
* reference run of chapter15.do. Graphs and bootstrap bands are left out.
clear all
do hansen_setup.do
parity_open ch15
tempfile r1 r2 r3 r5

* 15.x  The three-variable quarterly VAR
use "$h/FRED-QD", clear
tsset time
gen gdp = 100*ln(gdpc1)
gen price = 100*ln(gdpctpi)
gen y1 = D.gdp
gen y2 = D.price
gen y3 = fedfunds
varsoc y1 y2 y3, maxlag(8)
fsoc sec15_13_soc1
var y1 y2 y3, lag(1/6)
pnz sec15_13_var1
irf create var1, set("`r1'", replace) step(20)
firf sec15_13_oirf_y3_y1 "`r1'" var1 y3 y1 oirf 1 2 4 8 12 20
firf sec15_13_coirf_y3_y1 "`r1'" var1 y3 y1 coirf 1 2 4 8 12 20

* Kilian (2009): the world oil market
use "$h/Kilian2009", clear
gen supply = -oil
varsoc supply output price, maxlag(24)
fsoc sec15_13_soc2
var supply output price, lag(1/4)
pnz sec15_13_var2
irf create var2, set("`r2'", replace) step(24)
firf sec15_22_oirf_supply_price "`r2'" var2 supply price oirf 0 1 3 6 12 24
firf sec15_22_oirf_output_price "`r2'" var2 output price oirf 0 1 3 6 12 24

* Blanchard and Perotti (2002): short-run restrictions
use "$h/FRED-QD", clear
tsset time
gen gdp = 100*ln(gdpc1)
gen gov = 100*ln(gcec1)
gen tax = 100*ln(fgrecptx)
gen time2 = time^2
varsoc gdp tax gov, maxlag(8) exog(time time2)
fsoc sec15_13_soc3
matrix A = (1,0,0\0,1,-2.08\.,.,1)
matrix B = (.,0,0\.,.,0\0,0,.)
svar gov tax gdp, lags(1/5) aeq(A) beq(B) exog(time time2)
matrix Ahat = e(A)
matrix Bhat = e(B)
local k = 0
foreach ij in "3 1" "3 2" "1 1" "2 1" "2 2" "3 3" {
    local ++k
    tokenize `ij'
    if `k' <= 2 psc sec15_24_svar_A`1'`2' Ahat[`1', `2']
    else psc sec15_24_svar_B`1'`2' abs(Bhat[`1', `2'])
}
irf create var3, set("`r3'", replace) step(16)
firf sec15_24_sirf_gov_gdp "`r3'" var3 gov gdp sirf 0 1 2 4 8 16
firf sec15_24_sirf_tax_gdp "`r3'" var3 tax gdp sirf 0 1 2 4 8 16

* Blanchard and Quah (1989): long-run restrictions
use "$h/FRED-QD", clear
tsset time
gen gdp = 100*ln(gdpc1)
gen dgdp = d.gdp
gen ur = -unrate
varsoc dgdp ur, maxlag(12) exog(time)
fsoc sec15_13_soc4
var dgdp ur, lags(1/4)
matrix S = e(Sigma)
psc sec15_25_bq_sigma11 S[1,1]
psc sec15_25_bq_sigma21 S[2,1]
psc sec15_25_bq_sigma22 S[2,2]
reg d.dgdp L.dgdp L.ur L(1/3).D.dgdp L(1/3).D.ur
pex sec15_25_bq_ec1
reg d.ur L.dgdp L.ur L(1/3).D.dgdp L(1/3).D.ur
pex sec15_25_bq_ec2
matrix C = (.,0\.,.)
svar dgdp ur, lags(1/4) lreq(C) exog(time)
irf create var5, set("`r5'", replace) step(24)
firf sec15_25_sirf_dgdp_ur "`r5'" var5 dgdp ur sirf 0 1 2 4 8 12 24
firf sec15_25_sirf_ur_ur "`r5'" var5 ur ur sirf 0 1 2 4 8 12 24
firf sec15_25_sfevd_dgdp_dgdp "`r5'" var5 dgdp dgdp sfevd 1 2 4 8 12 24
firf sec15_25_sfevd_dgdp_ur "`r5'" var5 dgdp ur sfevd 1 2 4 8 12 24

parity_close
