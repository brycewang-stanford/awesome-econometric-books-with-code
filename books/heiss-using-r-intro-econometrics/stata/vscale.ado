*! vscale.ado -- multiply e(V) by a factor (book-local): another small-sample convention
program define vscale, eclass
    args factor
    tempname V
    matrix `V' = e(V)*(`factor')
    ereturn repost V = `V'
end
