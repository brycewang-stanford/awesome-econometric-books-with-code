* Sheppard, Chapter 16 (ch16.do): the pandas examples of section 16.6 --
* summary statistics of US state GDP growth and of the NSW experiment, group
* means, and the t-test of the change in income.
clear all
do pye_setup.do
parity_open ch16

* pdescribe <id> <varlist>: n, mean, sd, min, type-7 quartiles, max of each variable
capture program drop pdescribe
program define pdescribe
    gettoken id 0 : 0
    local args
    foreach v of local 0 {
        quietly summarize `v'
        local args `args' n_`v' `r(N)' mean_`v' `r(mean)' sd_`v' `r(sd)' min_`v' `r(min)' max_`v' `r(max)'
        mata: x = st_data(., "`v'")
        foreach p in 25 50 75 {
            mata: st_local("q", strofreal(q7(x, `p'/100), "%21.0g"))
            local args `args' p`p'_`v' `q'
        }
    }
    pnum `id' `args'
end

* pgroup <id> <prefix> <groupvar> <varlist>: means of varlist in each group
capture program drop pgroup
program define pgroup
    gettoken id 0 : 0
    gettoken prefix 0 : 0
    gettoken g 0 : 0
    local args
    quietly levelsof `g', local(levels)
    foreach l of local levels {
        foreach v of local 0 {
            quietly summarize `v' if `g' == `l'
            local args `args' `v'_`prefix'`l' `r(mean)'
        }
    }
    pnum `id' `args'
end

* ---- US state GDP ----
pye_use state_gdp
local args
foreach y in 2009 2010 2011 {
    quietly summarize gdp_growth_`y'
    local args `args' mean_gdp_growth_`y' `r(mean)'
}
pnum sec16_6_gdp_mean `args'

local args
quietly levelsof region, local(regions)
foreach r of local regions {
    foreach y in 2009 2010 {
        quietly summarize gdp_growth_`y' if region == "`r'"
        local args `args' mean_`y'_`r' `r(mean)' sd_`y'_`r' `r(sd)'
    }
}
pnum sec16_6_gdp_region `args'

pdescribe sec16_6_gdp_describe gdp_2009 gdp_2010 gdp_2011 gdp_2012 gdp_growth_2009 gdp_growth_2010 gdp_growth_2011 gdp_growth_2012

* ---- NSW ----
pye_use nsw
pdescribe sec16_6_nsw_describe Observation Treated Age Education Black Hispanic Married Income_before Income_after
generate double Minority = Black + Hispanic
pgroup sec16_6_nsw_by_treated t Treated Observation Age Education Black Hispanic Married Income_before Income_after Minority
pgroup sec16_6_nsw_by_minority m Minority Observation Treated Age Education Black Hispanic Married Income_before Income_after
generate mm = 10 * Minority + Married
local args
foreach l in 0 1 10 11 {
    local lab = cond(`l' < 10, "0`l'", "`l'")
    foreach v in Observation Treated Age Education Black Hispanic Income_before Income_after {
        quietly summarize `v' if mm == `l'
        local args `args' `v'_mm`lab' `r(mean)'
    }
}
pnum sec16_6_nsw_by_min_mar `args'

generate double income_diff = Income_after - Income_before
ttest income_diff, by(Treated) unequal reverse
pnum sec16_6_nsw_ttest diff r(mu_1)-r(mu_2) se r(se) t r(t) df r(df_t) p r(p) p_greater r(p_u)

parity_close
