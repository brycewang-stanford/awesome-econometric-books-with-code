*! lamnz.ado -- r(nz): number of non-zero slopes in row # of _LB (see lampath.ado)
program define lamnz, rclass
    syntax , row(integer)
    local k = colsof(_LB) - 1
    local nz 0
    forvalues c = 1/`k' {
        if _LB[`row', `c'] != 0 local ++nz
    }
    return scalar nz = `nz'
end
