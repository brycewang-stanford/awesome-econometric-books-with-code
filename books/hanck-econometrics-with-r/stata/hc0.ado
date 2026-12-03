*! hc0.ado -- remove the N/(N-K) factor from e(V): V * (N - K)/N.
* After regress, vce(robust) this gives HC0 (R's sandwich()); after newey,
* R's NeweyWest() with its default adjust = FALSE.
program define hc0, eclass
    tempname V
    matrix `V' = e(V) * e(df_r) / e(N)
    ereturn repost V = `V'
end
