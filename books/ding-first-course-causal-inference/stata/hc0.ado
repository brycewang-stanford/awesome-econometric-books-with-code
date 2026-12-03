*! hc0.ado -- after regress, vce(robust): rescale e(V) to HC0 (no N/(N-K)), as RATS
program define hc0, eclass
    tempname V
    matrix `V' = e(V)*e(df_r)/e(N)
    ereturn repost V = `V'
end
