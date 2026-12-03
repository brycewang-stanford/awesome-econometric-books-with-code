* Mitchell (2021), Chapter 8 -- categorical by categorical interactions.
clear all
do ivrm_setup.do
parity_open ch08

* 8.2 2 x 2
use "$iv/opt-2by2", clear
regress opt i.treat##i.depstat
pex sec8_2_ols
margins treat#depstat
pmg sec8_2_cells
plcs sec8_2_simple "2.treat" "2.treat + 2.treat#2.depstat"
lincom 2.treat#2.depstat
plc sec8_2_inter

* 8.3 2 x 3
use "$iv/opt-2by3-ex1", clear
regress opt i.treat##i.depstat
pex sec8_3_ols
margins treat#depstat
pmg sec8_3_cells
plcs sec8_3_simple "2.treat" "2.treat + 2.treat#2.depstat" "2.treat + 2.treat#3.depstat"
contrast r.treat#r.depstat, nowald
pmg sec8_3_inter
testparm i.treat#i.depstat
ptest sec8_3_inter_test
test (2.depstat + 2.treat#2.depstat = 0) (3.depstat + 2.treat#3.depstat = 0)
ptest sec8_3_dep_at_t2
lincom 2.treat#3.depstat - 2.treat#2.depstat
plc sec8_3_partial

use "$iv/opt-2by3-ex2", clear
regress opt i.treat##i.depstat
pex sec8_3_ex2_ols
plcs sec8_3_ex2_simple "2.treat" "3.treat" "2.treat + 2.treat#2.depstat" "3.treat + 3.treat#2.depstat"
contrast r.treat#r.depstat, nowald
pmg sec8_3_ex2_inter

* 8.4 3 x 3
use "$iv/opt-3by3", clear
regress opt i.treat##i.depstat
pex sec8_4_ols
margins treat#depstat
pmg sec8_4_cells
plcs sec8_4_simple "2.treat" "3.treat" "2.treat + 2.treat#2.depstat" "3.treat + 3.treat#2.depstat" ///
    "2.treat + 2.treat#3.depstat" "3.treat + 3.treat#3.depstat"
contrast r.treat#r.depstat, nowald
pmg sec8_4_inter
testparm i.treat#i.depstat
ptest sec8_4_inter_test
anova opt treat##depstat
test treat
pnum sec8_4_anova_treat stat r(F) df r(df) p Ftail(r(df),r(df_r),r(F))
test depstat
pnum sec8_4_anova_dep stat r(F) df r(df) p Ftail(r(df),r(df_r),r(F))

parity_close
