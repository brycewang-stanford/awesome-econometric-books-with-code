*! pgjr.ado -- export arch, noconstant arch(1) tarch(1) garch(1) in
* sp.garch(model="gjr")'s parametrisation (book-local parity helper).
* sp.garch: sigma2 = omega + (alpha + gamma 1[e<0]) e^2 + beta sigma2;
* Stata: arch e^2 + tarch e^2 1[e>0]; so alpha = arch + tarch, gamma = -tarch.
program define pgjr
    args id
    file write pfile "`id',omega," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
    quietly lincom [ARCH]L.arch + [ARCH]L.tarch
    file write pfile "`id',a1," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
    file write pfile "`id',g1," %21.0g (-_b[ARCH:L.tarch]) "," %21.0g (_se[ARCH:L.tarch]) _n
    file write pfile "`id',b1," %21.0g (_b[ARCH:L.garch]) "," %21.0g (_se[ARCH:L.garch]) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
