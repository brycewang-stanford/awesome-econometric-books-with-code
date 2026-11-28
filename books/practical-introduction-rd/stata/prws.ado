*! prws.ado -- export an rdwinselect table (book-local parity helper)
* prws <id> [approx]: per window j, bal<j> = balance p-value (only with
* approx, when it is a large-sample p-value), bin<j> = binomial p-value,
* n<j> = Obs<c (b) and Obs>=c (se), w<j> = right end of the window.
* Without approx the balance p-values are permutation p-values and go out
* as Monte Carlo scalars <id>_bal<j>. Without covariates there is no
* balance p-value.
program define prws
    args id approx
    tempname R
    matrix `R' = r(results)
    forvalues j = 1/`=rowsof(`R')' {
        if "`approx'" != "" & !missing(`R'[`j', 1]) {
            file write pfile "`id',bal`j'," %21.0g (`R'[`j', 1]) ",0" _n
        }
        file write pfile "`id',bin`j'," %21.0g (`R'[`j', 2]) ",0" _n
        file write pfile "`id',n`j'," %21.0g (`R'[`j', 3]) "," %21.0g (`R'[`j', 4]) _n
        file write pfile "`id',w`j'," %21.0g (`R'[`j', 6]) ",0" _n
        if "`approx'" == "" & !missing(`R'[`j', 1]) {
            file write pfile "`id'_bal`j',_scalar," %21.0g (`R'[`j', 1]) "," _n
        }
    }
end
