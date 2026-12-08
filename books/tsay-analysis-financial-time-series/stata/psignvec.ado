*! psignvec.ado -- export the columns of a matrix of eigenvectors (book-local)
* psignvec <id> <matrix> [<ncols>]: each column with the sign that makes its
* largest element in absolute value positive, terms r<i>c<j>, row by row.
program define psignvec
    args id M nc
    tempname A
    matrix `A' = `M'
    if "`nc'" == "" local nc = colsof(`A')
    forvalues j = 1/`nc' {
        local big 0
        local s 1
        forvalues i = 1/`=rowsof(`A')' {
            if abs(`A'[`i',`j']) > `big' {
                local big = abs(`A'[`i',`j'])
                local s = cond(`A'[`i',`j'] < 0, -1, 1)
            }
        }
        forvalues i = 1/`=rowsof(`A')' {
            matrix `A'[`i',`j'] = `s' * `A'[`i',`j']
        }
    }
    forvalues i = 1/`=rowsof(`A')' {
        forvalues j = 1/`nc' {
            file write pfile "`id',r`i'c`j'," %21.0g (`A'[`i',`j']) ",0" _n
        }
    }
end
