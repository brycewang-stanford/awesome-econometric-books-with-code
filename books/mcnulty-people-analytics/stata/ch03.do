* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 3 (ch03.do).
clear all
do hrpa_setup.do
parity_open ch03

import delimited using "$csv/salespeople.csv", clear asdouble

* means, variances, standard deviations (na.rm = TRUE)
quietly summarize sales
local n = r(N)
local vs = r(Var)
local ss = r(sd)
local ms = r(mean)
quietly summarize promoted
local mp = r(mean)
quietly summarize performance
local mf = r(mean)
pnum ex3_1 mean_sales `ms' mean_promoted `mp' mean_performance `mf' var_sales `vs' sd_sales `ss' ///
    popvar_sales (`n'-1)/`n'*`vs' popsd_sales sqrt((`n'-1)/`n')*`ss'

* covariance and correlations
quietly correlate sales customer_rate, covariance
local cov = r(cov_12)
local nc = r(N)
quietly pwcorr sales customer_rate promoted
matrix C = r(C)
preserve
drop if missing(promoted, sales, customer_rate, performance)
quietly spearman sales performance
local rho = r(rho)
quietly ktau sales performance
local tau = r(tau_b)
restore
pnum ex3_2 cov `cov' popcov (`nc'-1)/`nc'*`cov' r_sales_custrate C[1,2] r_sales_promoted C[1,3] ///
    spearman `rho' kendall_b `tau'

* confidence interval from the 100-rating sample (same rows as Python)
preserve
import delimited using "$csv/custrate100.csv", clear asdouble
ttest customer_rate == 0
pnum ex3_3 mean r(mu_1) se r(se) lower r(mu_1)-invttail(r(df_t),0.025)*r(se) upper r(mu_1)+invttail(r(df_t),0.025)*r(se)
restore

* Welch t test, performance 1 vs 4
ttest sales if inlist(performance, 1, 4), by(performance) unequal
pnum ex3_4 diff r(mu_1)-r(mu_2) se r(se) t r(t) df r(df_t) p r(p)

* cor.test after dropping incomplete rows
drop if missing(promoted, sales, customer_rate, performance)
quietly correlate sales customer_rate
local r = r(rho)
local n = r(N)
local t = `r'*sqrt(`n'-2)/sqrt(1-`r'^2)
local z = atanh(`r')
local h = invnormal(0.975)/sqrt(`n'-3)
pnum ex3_5 r `r' t `t' p 2*ttail(`n'-2,abs(`t')) lower tanh(`z'-`h') upper tanh(`z'+`h')

* chi-squared test of independence
tabulate promoted performance, chi2
pnum ex3_6 chi2 r(chi2) p r(p)

parity_close
