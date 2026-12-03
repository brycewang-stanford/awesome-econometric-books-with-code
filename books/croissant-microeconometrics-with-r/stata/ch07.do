* Croissant, Microeconometrics with R, Chapter 7 (ch07.do).
clear all
do mx_setup.do
parity_open ch07

* 7.1
use "$mx/sibling_educ.dta", clear
replace experience = experience/52
gen exp2 = experience^2
gen lwage = log(wage)
regress lwage educ experience exp2
pex sec7_1_wage
regress lwage educ experience exp2 ability
pex sec7_1_wage_ability
correlate educ ability
pnum sec7_1_cor cor r(rho)

use "$mx/loan_market.dta", clear
gen q = log(loans)
rename (prime_rate aaa_rate treas_rate) (p d s)
regress q p d
pex sec7_1_ols_d
regress q p s
pex sec7_1_ols_s
regress q d s
pex sec7_1_ols_q
scalar qd = _b[d]
scalar qs = _b[s]
regress p d s
pex sec7_1_ols_p
pnum sec7_1_ils d qd/_b[d] s qs/_b[s]

* 7.2
import delimited using "$mx/sim_iv.csv", clear
regress x w
predict xh
regress y x
scalar b_ols = _b[x]
regress y exw
scalar b_ivo = _b[exw]
regress y xh
pnum sec7_2_sim ols b_ols ivo b_ivo iv _b[xh]

use "$mx/tracks_side.dta", clear
regress povb segregation
pex sec7_2_lm_yx
correlate segregation raildiv
scalar rho = r(rho)
regress segregation raildiv
pex sec7_2_lm_xw
pnum sec7_2_first cor rho F e(F) r2 e(r2)
scalar b_xw = _b[raildiv]
predict hseg
regress povb hseg
pex sec7_2_lm_yhx
regress povb raildiv
pex sec7_2_lm_yw
pnum sec7_2_wald ratio _b[raildiv]/b_xw
ivregress 2sls povb (segregation = raildiv), small
pex sec7_2_iv

* 7.3 slave trade; colony labels: none uk france portugal belgium spain germany italy
use "$mx/necountries_slave_trade.dta", clear
gen lgdp = log(gdp)
gen lsl = log(slavesarea)
decode colony, gen(col)
gen c_france = col == "france"
gen c_portugal = col == "portugal"
gen c_belgium = col == "belgium"
gen c_Other = !inlist(col, "uk", "france", "portugal", "belgium")
local C c_france c_portugal c_belgium c_Other
regress lgdp lsl `C'
pex sec7_3_ols
regress lsl `C' atlantic indian redsea sahara
pex sec7_3_first
pnum sec7_3_first_r2 r2 e(r2)
predict hlsl
regress lgdp hlsl
pex sec7_3_second
predict u2, resid
gen one = 1
mata:
y = st_data(., "lgdp")
W = st_data(., "one `C' redsea atlantic sahara indian")
Z = st_data(., "one lsl `C'")
ZPW = cross(Z, W)
function gmm(u, W, Z, ZPW, y, V) {
    S = cross(W:*abs(u), W:*abs(u))
    V = luinv(ZPW*luinv(S)*ZPW')
    return(V*(ZPW*luinv(S)*cross(W, y)))
}
V1 = V2 = .
b1 = gmm(st_data(., "u2"), W, Z, ZPW, y, V1)
b2 = gmm(y - Z*b1, W, Z, ZPW, y, V2)
st_numscalar("g_b", b1[2]); st_numscalar("g_s1", sqrt(V1[2,2])); st_numscalar("g_s2", sqrt(V2[2,2]))
end
pnum sec7_3_gmm coef g_b sd1 g_s1 sd2 g_s2
ivregress 2sls lgdp `C' (lsl = atlantic indian redsea sahara), small
pterms sec7_3_iv _cons _cons c_france c_france c_portugal c_portugal c_belgium c_belgium c_Other c_Other lsl lsl
estat firststage
matrix fs = r(singleresults)
scalar weak = fs[1, 4]
estat endogenous
scalar wu = r(wu)
estat overid
pnum sec7_3_iv_diag weak weak wu_hausman wu sargan r(sargan)

* 7.3.4 watermelon 3SLS
use "$mx/watermelon.dta", clear
sort year
gen yn = y - n
gen hn = h - n
gen pw = p - w
gen lp = p[_n-1]
gen lpc = pc[_n-1]
gen lpv = pv[_n-1]
drop if inlist(year, 1930, 1951)
reg3 (q lp lpc lpv d1 d2) (h pw q) (p hn yn pf), endog(pw hn) exog(w n)
local T
foreach t in q:_cons q:lp q:lpc q:lpv q:d1 q:d2 h:_cons h:pw h:q p:_cons p:yn p:pf p:hn {
    local T `T' `t' `t'
}
pterms sec7_3_3sls `T'

* 7.4 twins
use "$mx/twins.dta", clear
gen lnearn = log(earning)
gen age2 = age^2/100
regress lnearn educ age age2
pex sec7_4_twins_ols
xtset family twin
xtreg lnearn educ, fe
pex sec7_4_lsdv
foreach v in lnearn educ {
    bysort family: egen m_`v' = mean(`v')
}
gen learning = lnearn - m_lnearn
gen weduc = educ - m_educ
regress learning weduc, noconstant
pex sec7_4_within
sort family twin
by family: gen dl = lnearn - lnearn[_n-1]
by family: gen de = educ - educ[_n-1]
regress dl de, noconstant
pex sec7_4_fd

* tobinq
use "$mx/tobinq.dta", clear
xtset cusip year
xtreg ikn qn, fe
pex sec7_4_qw
scalar Ff = e(F_f)
estimates store fe
xtreg ikn qn, re
hausman fe .
pnum sec7_4_tests pFtest Ff phtest r(chi2)

parity_close
