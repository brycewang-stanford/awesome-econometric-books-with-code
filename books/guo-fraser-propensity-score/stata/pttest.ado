*! pttest.ado -- pttest <id> <var> <group> [tag] [if]: Stata ttest difference and t
program define pttest
    syntax anything [if]
    tokenize `anything'
    local id `1'
    local v `2'
    local g `3'
    local tag `4'
    quietly ttest `v' `if', by(`g')
    file write pfile "`id',diff`tag'," %21.0g (r(mu_1)-r(mu_2)) ",0" _n
    file write pfile "`id',t`tag'," %21.0g (r(t)) ",0" _n
end
