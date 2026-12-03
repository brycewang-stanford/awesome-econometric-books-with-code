* Hansen, Probability and Statistics for Economists, Chapter 6 (ch06.do):
* chapter6.R in Stata.
clear all
do hps_setup.do
parity_open ch06

cpsload
keep if race == 2 & marital <= 2 & female == 1 & experience == 12

* Ex. 6.1
foreach v in wage lwage education {
    quietly summarize `v', detail
    local m_`v' = r(mean)
    local sd_`v' = r(sd)
    local n = r(N)
    local sdn_`v' = r(sd)*sqrt((r(N) - 1)/r(N))
    if "`v'" == "wage" local med = r(p50)
}
pnum ex6_1 n `n' mean_wage `m_wage' mean_lwage `m_lwage' mean_education `m_education'
pnum ex6_1 sdn_wage `sdn_wage' sdn_lwage `sdn_lwage' sdn_education `sdn_education'
pnum ex6_1 gmean exp(`m_lwage') median `med'
pnum ex6_1 sd_wage `sd_wage' sd_lwage `sd_lwage' sd_education `sd_education'

* Ex. 6.2
mean wage education
pex ex6_2

* Ex. 6.3
correlate wage education, covariance
local c = r(cov_12)
correlate wage education
pnum ex6_3 cov `c' corr r(rho)

parity_close
