*! rdbc.ado -- rdrobust's "Bias-Corrected" row: bias-corrected estimate with the conventional s.e.
* rdbc <y> <x> [if], c(#)   posts b[rd] = e(tau_bc) and V = e(se_tau_cl)^2 (normal inference)
program define rdbc, eclass
    syntax varlist(min=2 max=2) [if], c(real)
    marksample touse
    gettoken y x : varlist
    quietly rdrobust `y' `x' if `touse', c(`c')
    tempname b V
    matrix `b' = (e(tau_bc))
    matrix `V' = (e(se_tau_cl)^2)
    matrix colnames `b' = rd
    matrix colnames `V' = rd
    matrix rownames `V' = rd
    ereturn post `b' `V', esample(`touse')
    ereturn display
end
