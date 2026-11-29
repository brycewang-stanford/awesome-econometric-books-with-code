* Hansen, Econometrics, Chapter 8: restricted estimation -- Stata reference
* run of chapter8.do (the Mankiw-Romer-Weil growth regression).
clear all
do hansen_setup.do
parity_open ch08

use "$h/MRW1992", clear
gen lndY = log(Y85) - log(Y60)
gen lnY60 = log(Y60)
gen lnI = log(invest/100)
gen lnG = log(pop_growth/100 + 0.05)
gen lnS = log(school/100)

reg lndY lnY60 lnI lnG lnS if N == 1, r
pex sec8_10_ols
mat b = e(b)'
mat V = e(V)

gen dIG = lnI - lnG
gen dSG = lnS - lnG
reg lndY lnY60 dIG dSG if N == 1, r
pex sec8_10_cls_transformed

constraint define 1 lnI + lnG + lnS = 0
cnsreg lndY lnY60 lnI lnG lnS if N == 1, constraints(1) r
pex sec8_10_cnsreg

mata:
    data = st_data(., ("lnY60", "lnI", "lnG", "lnS", "lndY", "N"))
    data_select = select(data, data[., 6] :== 1)
    y = data_select[., 5]
    n = rows(y)
    x = (data_select[., 1..4], J(n, 1, 1))
    k = cols(x)
    invx = invsym(x'*x)
    b_ols = st_matrix("b")
    V_ols = st_matrix("V")
    R = (0\1\1\1\0)
    b_emd = b_ols - V_ols*R*invsym(R'*V_ols*R)*R'*b_ols
    e_emd = J(1, k, y - x*b_emd)
    xe_emd = x :* e_emd
    V_2 = (n/(n-k+1))*invx*(xe_emd'*xe_emd)*invx
    V_emd = V_2 - V_2*R*invsym(R'*V_2*R)*R'*V_2
    st_matrix("b_emd", b_emd)
    st_matrix("V_emd", V_emd)
end
local names lnY60 lnI lnG lnS _cons
forvalues j = 1/5 {
    local nm : word `j' of `names'
    file write pfile "sec8_10_emd,`nm'," %21.0g (b_emd[`j', 1]) "," %21.0g (sqrt(V_emd[`j', `j'])) _n
}

parity_close
