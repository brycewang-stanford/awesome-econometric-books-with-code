*! phdf.ado -- Hamilton's Dickey-Fuller statistics after regress (book-local)
* phdf <id> <rho term> [zeta terms]: terms T_rho = e(N)*(rho-1)/(1-sum zeta)
* [17.4.7], [17.7.35] and t = (rho-1)/se [17.4.9].
program define phdf
    gettoken id 0 : 0
    gettoken r 0 : 0
    local corr 1
    foreach z of local 0 {
        local corr `corr'-_b[`z']
    }
    pnum `id' T_rho e(N)*(_b[`r']-1)/(`corr') t (_b[`r']-1)/_se[`r']
end
