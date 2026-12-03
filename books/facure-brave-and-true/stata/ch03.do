* Facure, Chapter 3 -- Stats Review: The Most Dangerous Equation (ch03.do).
* Reads the simulated experiment written by ch03_stats_review.py.
clear all
do fb_setup.do
parity_open ch03

fbcsv online_classroom.csv
keep if format_blended == 0
mean falsexam if format_ol == 1
local m1 = _b[falsexam]
local s1 = _se[falsexam]
mean falsexam if format_ol == 0
local m0 = _b[falsexam]
local s0 = _se[falsexam]
pnum ex3_1 mean_online `m1' se_online `s1' mean_f2f `m0' se_f2f `s0'
pnum ex3_3 lo_online `m1'-2*`s1' hi_online `m1'+2*`s1' lo_f2f `m0'-2*`s0' hi_f2f `m0'+2*`s0'

ttest falsexam, by(format_ol) unequal reverse
* with reverse, mu_1 is format_ol == 1 (online)
local d = r(mu_1) - r(mu_2)
local se = r(se)
local z = `d'/`se'
pnum ex3_4 diff `d' se `se' z r(t) lo `d'-1.96*`se' hi `d'+1.96*`se' p_normal normal(`z')
local out
foreach q in 975 995 9995 {
    local lab = cond(`q' == 975, "ci95", cond(`q' == 995, "ci99", "ci999"))
    local c = invnormal(0.`q')
    local out `out' `lab'_lo `d'-`c'*`se' `lab'_hi `d'+`c'*`se'
}
pnum ex3_5 `out'
local zm1 = (`d' + 1)/`se'
pnum ex3_6 z_h0_0 `z' p_h0_0 normal(`z') z_h0_m1 `zm1' p_h0_m1 normal(`zm1')

fbcsv ch03_experiment.csv sim
quietly summarize x
* NumPy's std() divides by n
local mu = r(mean)
local se = sqrt(r(Var)*(r(N)-1)/r(N))/sqrt(r(N))
local z99 = invnormal(0.995)
pnum ex3_2 mu `mu' se `se' lo95 `mu'-2*`se' hi95 `mu'+2*`se' lo99 `mu'-`z99'*`se' hi99 `mu'+`z99'*`se'

parity_close
