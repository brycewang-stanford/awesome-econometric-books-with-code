*! pgjr.ado -- export arch, arch(1) tarch(1) garch(1) in sp.garch(model="gjr")'s parametrisation
* sp.garch: sigma2 = omega + (alpha + gamma 1[e<0]) e^2 + beta sigma2;
* Stata: arch e^2 + tarch e^2 1[e>0]; so alpha = arch + tarch, gamma = -tarch.
program define pgjr
    args id
    file write pfile "`id',_cons," %21.0g (_b[_cons]) "," %21.0g (_se[_cons]) _n
    file write pfile "`id',omega," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
    quietly lincom [ARCH]L.arch + [ARCH]L.tarch
    file write pfile "`id',alpha1," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
    file write pfile "`id',gamma1," %21.0g (-_b[ARCH:L.tarch]) "," %21.0g (_se[ARCH:L.tarch]) _n
    file write pfile "`id',beta1," %21.0g (_b[ARCH:L.garch]) "," %21.0g (_se[ARCH:L.garch]) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
