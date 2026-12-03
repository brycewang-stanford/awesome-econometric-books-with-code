* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 6 --
* statistical models and confidence intervals (ch06.do). Reads the simulated
* data written by ch06_stats_models.py.
clear all
do cir_setup.do
parity_open ch06

circsv ch06_s1 sim
tabstat satisfaction, by(update_frequency) stat(mean) save
pnum ex6_1 weekly r(Stat1)[1,1] daily r(Stat2)[1,1]
local out
forvalues a = 0/1 {
    forvalues b = 0/1 {
        quietly summarize satisfaction if customer_type == `a' & update_frequency == `b'
        local out `out' m`a'`b' `r(mean)'
    }
}
stratest satisfaction update_frequency customer_type
pnum ex6_2 `out' estimate r(est)

circsv ch06_s2 sim
stratest satisfaction update_frequency customer_type business_hours
local a = r(est)
stratest satisfaction update_frequency customer_type customer_service
pnum ex6_3 hours `a' service r(est)
regress satisfaction update_frequency customer_type business_hours
pex ex6_5

circsv ch06_s3 sim
local out
foreach b of numlist 3/20 30 {
    ntile q = num_users, n(`b')
    stratest satisfaction update_frequency q
    local out `out' b`b' `r(est)'
    drop q
}
pnum ex6_4 `out'
regress satisfaction update_frequency num_users
pex ex6_6

circsv ch06_s4 sim
regress satisfaction update_frequency num_users
pex ex6_7
regress satisfaction update_frequency c.num_users##c.num_users##c.num_users
pcoef ex6_8 update_frequency=update_frequency
quietly summarize num_users
local lo = r(min)
local hi = r(max)
q7 num_users, p(`=1/3')
local k1 = r(q)
q7 num_users, p(`=2/3')
local k2 = r(q)
mkspline h = num_users, cubic knots(`lo' `k1' `k2' `hi')
regress satisfaction update_frequency h*
pcoef ex6_9 update_frequency=update_frequency
ntile q = num_users, n(20)
stratest satisfaction update_frequency q
pnum ex6_10 estimate r(est)

circsv ch06_sr sim
regress satisfaction update_frequency
pex ex6_11
regress satisfaction update_frequency business_hours customer_type
pex ex6_12
teffects ipw (satisfaction) (update_frequency business_hours customer_type), ate
pnum ex6_13 estimate r(table)[1,1] se r(table)[2,1]

parity_close
