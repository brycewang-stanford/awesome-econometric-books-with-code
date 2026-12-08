*! psenw.ado -- Wilcoxon signed-rank sensitivity bound in double precision
* psenw <id> <var> <gamma> [<gamma> ...]: the upper bound of DOS2::senWilcox
* (Pratt: zeros are ranked, then given no weight), with |d| ranked in double
* precision. rbounds ranks |d| stored as float for its statistic, which ties
* differences that agree to 7 digits (see ch19.do). Exports g<k>.
program define psenw
    gettoken id 0 : 0
    gettoken v 0 : 0
    tempvar a r
    gen double `a' = abs(`v')
    egen double `r' = rank(`a') if !missing(`v')
    quietly replace `r' = 0 if `v' == 0
    quietly summarize `r' if `v' > 0
    local t = r(sum)
    tempvar r2
    gen double `r2' = `r'^2
    quietly summarize `r'
    local s1 = r(sum)
    quietly summarize `r2'
    local s2 = r(sum)
    local k = 0
    foreach g of local 0 {
        local ++k
        local p = `g'/(1+`g')
        local pv = normal(-(`t'-`p'*`s1')/sqrt(`p'*(1-`p')*`s2'))
        pnum `id' g`k' `pv'
    }
end
