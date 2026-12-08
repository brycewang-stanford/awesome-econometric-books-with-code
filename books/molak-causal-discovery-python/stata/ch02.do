* Molak, Causal Inference and Discovery in Python, Chapter 2 (ch02.do).
clear all
do cd_setup.do
parity_open ch02

* 2.1 probabilities from the book-buying SCM
import delimited using "$sim/ch02_books.csv", clear asdouble
foreach v in a b {
    quietly summarize `v'
    local p`v' = r(mean)
}
quietly summarize a if b == 1
local pa_b = r(mean)
quietly summarize b if a == 1
pnum ex2_1 pa `pa' pb `pb' pa_b `pa_b' pb_a r(mean)

* 2.2 interventions: means, variances with divisor n, correlations
import delimited using "$sim/ch02_interv.csv", clear asdouble
foreach v in b_obs b_doa b_dob {
    quietly summarize `v'
    local m_`v' = r(mean)
    local v_`v' = r(Var)*(r(N)-1)/r(N)
}
quietly correlate a b_obs
local r_obs = r(rho)
quietly correlate a b_dob
local r_dob = r(rho)
quietly regress b_dob a
local p_dob = 2*ttail(e(df_r),abs(_b[a]/_se[a]))
pnum ex2_2 mean_obs `m_b_obs' var_obs `v_b_obs' r_obs `r_obs' mean_doa `m_b_doa' var_doa `v_b_doa' mean_dob `m_b_dob' var_dob `v_b_dob' r_dob `r_dob' p_dob `p_dob'

* 2.3 Spearman correlations
import delimited using "$sim/ch02_spear_a.csv", clear asdouble
quietly spearman x y
pnum ex2_3 rho_all r(rho) p_all r(p)
import delimited using "$sim/ch02_spear_b.csv", clear asdouble
quietly spearman x y
pnum ex2_3b rho_tails r(rho) p_tails r(p)

parity_close
