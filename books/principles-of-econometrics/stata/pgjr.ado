*! pgjr.ado -- export arch, arch(1) garch(1) tarch(1) [archm] in the GJR form
* that StatsPAI reports: mu, [archm], omega, alpha = arch + tarch, gamma =
* -tarch, beta = garch (Stata writes the threshold term on positive shocks).
program define pgjr
    args id
    local m = cond(colnumb(e(b), "ARCHM:sigma2") < ., 1, 0)
    file write pfile "`id',mu," %21.0g (_b[r:_cons]) "," %21.0g (_se[r:_cons]) _n
    if `m' file write pfile "`id',archm," %21.0g (_b[ARCHM:sigma2]) "," %21.0g (_se[ARCHM:sigma2]) _n
    file write pfile "`id',omega," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
    quietly lincom _b[ARCH:L.arch] + _b[ARCH:L.tarch]
    file write pfile "`id',alpha_," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
    file write pfile "`id',gamma," %21.0g (-_b[ARCH:L.tarch]) "," %21.0g (_se[ARCH:L.tarch]) _n
    file write pfile "`id',beta," %21.0g (_b[ARCH:L.garch]) "," %21.0g (_se[ARCH:L.garch]) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
    file write pfile "`id'_ll,_scalar," %21.0g (e(ll)) "," _n
end
