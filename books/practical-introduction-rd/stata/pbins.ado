*! pbins.ado -- export the bins of rdplot, genvars (book-local parity helper)
* Per bin j (left to right): ybar<j> = mean of y (its s.e.), n<j> = number
* of observations, edge<j> = lower (b) and upper (se) end of the bin.
program define pbins
    args id
    preserve
    quietly {
        keep if !missing(rdplot_id)
        gen long _one = 1
        collapse (first) rdplot_mean_y rdplot_se_y rdplot_min_bin rdplot_max_bin ///
            rdplot_mean_bin (sum) nobs_bin = _one, by(rdplot_id)
        sort rdplot_mean_bin
    }
    forvalues j = 1/`=_N' {
        local se = cond(missing(rdplot_se_y[`j']), 0, rdplot_se_y[`j'])
        file write pfile "`id',ybar`j'," %21.0g (rdplot_mean_y[`j']) "," %21.0g (`se') _n
        file write pfile "`id',n`j'," %21.0g (nobs_bin[`j']) ",0" _n
        file write pfile "`id',edge`j'," %21.0g (rdplot_min_bin[`j']) "," %21.0g (rdplot_max_bin[`j']) _n
    }
    restore
end
