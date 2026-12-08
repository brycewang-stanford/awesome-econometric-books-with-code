*! pfront.ado -- export a -frontier- fit: frontier coefficients (pex), then
* lnsig2v and lnsig2u with their standard errors, and the summary scalars
* sigma_u, sigma_v, sigma2, lambda, log likelihood and the LR test of sigma_u = 0
* as <id>_sigma.
program define pfront
    syntax name(name=id)
    pex `id'
    foreach eq in lnsig2v lnsig2u {
        file write pfile "`id',`eq'," %21.0g (_b[`eq':_cons]) "," %21.0g (_se[`eq':_cons]) _n
    }
    pnum `id'_sigma sigma_u e(sigma_u) sigma_v e(sigma_v) ///
        sigma2 e(sigma_u)^2+e(sigma_v)^2 lambda e(sigma_u)/e(sigma_v) ll e(ll) lr e(chi2_c)
end
