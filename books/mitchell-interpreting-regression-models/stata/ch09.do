* Mitchell (2021), Chapter 9 -- categorical by categorical by categorical interactions.
clear all
do ivrm_setup.do
parity_open ch09

* 9.2 2 x 2 x 2
use "$iv/opt-2by2by2", clear
regress opt i.treat##i.depstat##i.season
pex sec9_2_ols
margins treat#depstat#season
pmg sec9_2_cells
plcs sec9_2_td_by_season "2.treat#2.depstat" "2.treat#2.depstat + 2.treat#2.depstat#2.season"
lincom 2.treat#2.depstat#2.season
plc sec9_2_three_way
plcs sec9_2_simple "2.treat" "2.treat + 2.treat#2.season" "2.treat + 2.treat#2.depstat" ///
    "2.treat + 2.treat#2.depstat + 2.treat#2.season + 2.treat#2.depstat#2.season"

* 9.3 3 x 2 x 2
use "$iv/opt-3by2by2", clear
regress opt i.treat##i.depstat##i.season
pex sec9_3_ols
testparm i.treat#i.depstat#i.season
ptest sec9_3_three_test
plcs sec9_3_td_by_season "2.treat#2.depstat" "3.treat#2.depstat" ///
    "2.treat#2.depstat + 2.treat#2.depstat#2.season" "3.treat#2.depstat + 3.treat#2.depstat#2.season"
test (2.treat#2.depstat + 2.treat#2.depstat#2.season = 0) (3.treat#2.depstat + 3.treat#2.depstat#2.season = 0)
ptest sec9_3_td_test_s2

* 9.4 3 x 3 x 4: ANOVA
use "$iv/opt-3by3by4", clear
anova opt treat##depstat##season
foreach t in treat depstat season treat#depstat treat#season depstat#season treat#depstat#season {
    test `t'
    local id = subinstr("`t'", "#", "_", .)
    if "`t'" == "treat#depstat#season" local id three_way
    pnum sec9_4_`id' stat r(F) df r(df) p Ftail(r(df),r(df_r),r(F))
}

parity_close
