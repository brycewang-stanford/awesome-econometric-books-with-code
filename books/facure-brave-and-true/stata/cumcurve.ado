*! cumcurve.ado -- the book's cumulative sensitivity curve (fbfit.cumulative_curve)
* cumcurve <id> <y> <t> <score> <min_periods> <steps>
* Slope and standard error of `regress y t' among the top k units by score
* (stable sort, ties keep the data order), k = min_periods, min_periods +
* floor(N/steps), ..., N. Writes <id>,k<k>,b,se.
program define cumcurve
    args id y t score minp steps
    tempvar neg
    preserve
    gen double `neg' = -`score'
    sort `neg', stable
    local size = _N
    local step = floor(`size'/`steps')
    local rowlist
    forvalues r = `minp'(`step')`=`size'-1' {
        local rowlist `rowlist' `r'
    }
    foreach r in `rowlist' `size' {
        quietly regress `y' `t' in 1/`r'
        file write pfile "`id',k`r'," %21.0g (_b[`t']) "," %21.0g (_se[`t']) _n
    }
    restore
end
