*! pjo.ado -- vecrank trace and max statistics and eigenvalues: trace0.., max0.., lambda1..
program define pjo
    args id
    tempname T M L
    matrix `T' = e(trace)
    matrix `M' = e(max)
    matrix `L' = e(lambda)
    local k = e(k_eq)
    forvalues r = 0/`=`k'-1' {
        pnum `id' trace`r' `T'[1,`r'+1]
    }
    forvalues r = 0/`=`k'-1' {
        pnum `id' max`r' `M'[1,`r'+1]
    }
    forvalues r = 1/`k' {
        pnum `id' lambda`r' `L'[1,`r']
    }
end
