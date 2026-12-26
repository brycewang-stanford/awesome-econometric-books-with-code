* Chapter 20. Instrumental Variables
* https://brycewang-stanford.github.io/statspai-book/chapters/20-instrumental-variables.html
* Run from the book's folder.
cd data/ch20

* --- In StatsPAI, Stata and R: sp.ivreg; ivregress 2sls and ivreg2; feols ---
use card20, clear
ivregress 2sls lwage (educ = nearc4) exper expersq black south smsa, vce(robust) small
estat firststage

ivreg2 lwage (educ = nearc4) exper expersq black south smsa, robust small
weakiv

* --- The estimate, in StatsPAI, Stata and R ---
use adh20, clear
ivregress 2sls d_sh_empl_mfg t2 l_shind_manuf_cbp reg_* l_sh_popedu_c ///
    l_sh_popfborn l_sh_empl_f l_sh_routine33 l_task_outsource ///
    (d_tradeusch_pw = d_tradeotch_pw_lag) [aweight=timepwt48], vce(cluster statefip)
estat firststage

* --- The estimate in one picture ---
use bail_shifts, clear
encode cell, generate(when)
ivregress 2sls guilt i.when (jail3 = i.magistrate) ///
    [aweight=cases], vce(cluster tour) small
estat firststage
