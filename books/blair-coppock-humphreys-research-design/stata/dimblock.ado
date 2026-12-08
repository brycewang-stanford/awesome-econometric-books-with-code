*! dimblock.ado -- estimatr's blocked difference in means (block-size weights, Neyman variances)
* dimblock <y> <z> [if], block(<var>)   posts b[z] and V with df = N - 2 * blocks
program define dimblock, eclass
    syntax varlist(min=2 max=2) [if], block(varname)
    marksample touse
    gettoken y z : varlist
    tempname b V
    mata: _dimblock("`y'", "`z'", "`block'", "`touse'")
    matrix `b' = (r_est)
    matrix `V' = (r_var)
    matrix colnames `b' = `z'
    matrix colnames `V' = `z'
    matrix rownames `V' = `z'
    ereturn post `b' `V', obs(`=r_N') dof(`=r_N - 2 * r_J') esample(`touse')
    ereturn display
end

mata:
void _dimblock(string scalar yv, string scalar zv, string scalar bv, string scalar touse)
{
    real colvector y, z, g, u, sel, y1, y0
    real scalar j, N, est, var, w
    y = st_data(., yv, touse)
    z = st_data(., zv, touse)
    g = st_data(., bv, touse)
    N = rows(y)
    u = uniqrows(g)
    est = 0
    var = 0
    for (j = 1; j <= rows(u); j++) {
        sel = (g :== u[j])
        y1 = select(y, sel :& (z :== 1))
        y0 = select(y, sel :& (z :== 0))
        w = (rows(y1) + rows(y0)) / N
        est = est + w * (mean(y1) - mean(y0))
        var = var + w^2 * (variance(y1) / rows(y1) + variance(y0) / rows(y0))
    }
    st_numscalar("r_est", est)
    st_numscalar("r_var", var)
    st_numscalar("r_N", N)
    st_numscalar("r_J", rows(u))
}
end
