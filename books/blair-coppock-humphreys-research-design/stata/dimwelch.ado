*! dimwelch.ado -- estimatr's difference in means (Neyman variance, Welch-Satterthwaite df)
* dimwelch <y> <z> [if]   posts b[z] and V; z is coded 0/1
program define dimwelch, eclass
    syntax varlist(min=2 max=2) [if]
    marksample touse
    gettoken y z : varlist
    quietly summarize `y' if `touse' & `z' == 1
    local m1 = r(mean)
    local a1 = r(Var) / r(N)
    local n1 = r(N)
    quietly summarize `y' if `touse' & `z' == 0
    local m0 = r(mean)
    local a0 = r(Var) / r(N)
    local n0 = r(N)
    local df = (`a1' + `a0')^2 / (`a1'^2 / (`n1' - 1) + `a0'^2 / (`n0' - 1))
    tempname b V
    matrix `b' = (`m1' - `m0')
    matrix `V' = (`a1' + `a0')
    matrix colnames `b' = `z'
    matrix colnames `V' = `z'
    matrix rownames `V' = `z'
    ereturn post `b' `V', obs(`=`n1' + `n0'') dof(`df') esample(`touse')
    ereturn scalar df_welch = `df'
    ereturn display
end
