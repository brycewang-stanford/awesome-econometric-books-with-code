* Stock and Watson 4e, Chapter 6 -- Table 6.1, equations 6.11-6.12 and the
* CPS exercises (ch6_caschools.do, ch6_7_ex_1_4.do).
clear all
do sw_setup.do
parity_open ch06

use "$sw/caschool.dta", clear
gen str_20 = (str < 20)
gen ts_lostr = testscr if str_20 == 1
gen ts_histr = testscr if str_20 == 0
gen elq1 = (el_pct < 1.9)
gen elq2 = (el_pct >= 1.9)*(el_pct < 8.8)
gen elq3 = (el_pct >= 8.8)*(el_pct < 23.0)
gen elq4 = (el_pct >= 23.0)
local k = 0
foreach cond in "1" "elq1==1" "elq2==1" "elq3==1" "elq4==1" {
    ttest ts_lostr = ts_histr if `cond', unpaired unequal
    pnum sec6_1_t`k' m_lo r(mu_1) m_hi r(mu_2) n_lo r(N_1) n_hi r(N_2) se r(se) t r(t) df r(df_t)
    local ++k
}
regress testscr str, r
pex sec6_2_ols
regress testscr str el_pct, r
pex sec6_3_ols
pnum sec6_3_fit r2 e(r2) r2a e(r2_a) ser e(rmse)

use "$sw/cps15_ex_ch6_ch7.dta", clear
gen Northeast = (gereg == 1)
gen Midwest = (gereg == 2)
gen South = (gereg == 3)
psum sec6_4_summ ahe bachelor female age Northeast Midwest South
regress ahe bachelor female, robust
pex sec6_4_c1
pnum sec6_4_c1_r2a r2a e(r2_a)
regress ahe bachelor female age, robust
pex sec6_4_c2
pnum sec6_4_c2_r2a r2a e(r2_a)
regress ahe bachelor female age Northeast Midwest South, robust
pex sec6_4_c3
pnum sec6_4_c3_r2a r2a e(r2_a)
test Northeast Midwest South
pnum sec6_4_c3_test F r(F) p r(p)

parity_close
