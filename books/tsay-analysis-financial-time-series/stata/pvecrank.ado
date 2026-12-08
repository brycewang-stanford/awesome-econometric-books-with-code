*! pvecrank.ado -- export vecrank, max: eigenvalues, trace and max statistics (book-local)
* pvecrank <id> <k>: terms lambda1..k, trace0..k-1, max0..k-1.
program define pvecrank
    args id k
    tempname L T M
    matrix `L' = e(lambda)
    matrix `T' = e(trace)
    matrix `M' = e(max)
    forvalues i = 1/`k' {
        pnum `id' lambda`i' `L'[1,`i']
    }
    forvalues r = 0/`=`k'-1' {
        pnum `id' trace`r' `T'[1,`=`r'+1'] max`r' `M'[1,`=`r'+1']
    }
end
