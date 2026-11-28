*! prplot.ado -- export an rdplot (book-local parity helper)
* Rows: J_l J_r (bins actually used), the global polynomial coef_l, coef_r.
program define prplot
    args id
    file write pfile "`id',J_l," %21.0g (e(J_star_l)) ",0" _n
    file write pfile "`id',J_r," %21.0g (e(J_star_r)) ",0" _n
    foreach s in l r {
        tempname C
        matrix `C' = e(coef_`s')
        forvalues j = 1/`=rowsof(`C')' {
            file write pfile "`id',coef_`s'`j'," %21.0g (`C'[`j', 1]) ",0" _n
        }
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
