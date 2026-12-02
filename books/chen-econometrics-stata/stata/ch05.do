* 陈强《计量经济学及Stata应用》2e, Chapter 5 -- Multiple regression
* (Chapter_05.do): the Cobb-Douglas production function (5.1) and the wage
* equation on grilic.dta with linear hypothesis tests (5.12).
* Dropped: list, line (graph).
clear all
do cq_setup.do
parity_open ch05

* 5.1
use "$cq/cobb_douglas.dta", clear
reg lny lnk lnl
pex sec5_1_ols
predict lny1
predict e,residual
forvalues i = 1/`=_N' {
    pnum sec5_1_pred yhat`i' lny1[`i'] e`i' e[`i']
}

* 5.12
use "$cq/grilic.dta", clear
reg lnw s expr tenure smsa rns
pex sec5_12_ols
vce
matrix V = e(V)
local names : colnames V
forvalues i = 1/6 {
    forvalues j = 1/`i' {
        local a : word `i' of `names'
        local b : word `j' of `names'
        pnum sec5_12_vce `a'_`b' V[`i',`j']
    }
}
reg lnw s expr tenure smsa rns,noc
pex sec5_12_noc

reg lnw s expr tenure smsa if rns
pex sec5_12_rns1
reg lnw s expr tenure smsa if ~rns
pex sec5_12_rns0
* the same sample as ~rns
reg lnw s expr tenure smsa if !rns

reg lnw s expr tenure smsa rns if s>=12
pex sec5_12_s12
reg lnw s expr tenure smsa if s>=12 & rns
pex sec5_12_s12_rns1

quietly reg lnw s expr tenure smsa rns
predict lnw1
predict e,residual
psum sec5_12_pred lnw1
quietly summarize e
pnum sec5_12_resid sd r(sd) min r(min) max r(max)

test s=0.1
pnum sec5_12_test_s F r(F) p r(p) df_r r(df_r)
dis ttail(752,0.45188757)*2
psc sec5_12_ttail2 ttail(752,0.45188757)*2
dis ttail(752,0.45188757)
psc sec5_12_ttail1 ttail(752,0.45188757)
test expr=tenure
pnum sec5_12_test_et F r(F) p r(p)
test expr+tenure=s
pnum sec5_12_test_ets F r(F) p r(p)

parity_close
