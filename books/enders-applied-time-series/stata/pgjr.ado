*! pgjr.ado -- export arch, [ar()] arch(1) tarch(1) garch(1) in sp.garch(model="gjr")'s parametrisation
* sp.garch: sigma2 = omega + (alpha + gamma 1[e<0]) e^2 + beta sigma2;
* Stata: arch e^2 + tarch e^2 1[e>0]; so alpha = arch + tarch, gamma = -tarch.
program define pgjr
    args id
    file write pfile "`id',_cons," %21.0g (_b[_cons]) "," %21.0g (_se[_cons]) _n
    capture local b = _b[ARMA:L.ar]
    if !_rc {
        file write pfile "`id',ar1," %21.0g (_b[ARMA:L.ar]) "," %21.0g (_se[ARMA:L.ar]) _n
        capture local b = _b[ARMA:L2.ar]
        if !_rc file write pfile "`id',ar2," %21.0g (_b[ARMA:L2.ar]) "," %21.0g (_se[ARMA:L2.ar]) _n
    }
    file write pfile "`id',omega," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
    quietly lincom [ARCH]L.arch + [ARCH]L.tarch
    file write pfile "`id',alpha1," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
    file write pfile "`id',gamma1," %21.0g (-_b[ARCH:L.tarch]) "," %21.0g (_se[ARCH:L.tarch]) _n
    file write pfile "`id',beta1," %21.0g (_b[ARCH:L.garch]) "," %21.0g (_se[ARCH:L.garch]) _n
    capture local b = _b[lndfm2:_cons]
    if !_rc file write pfile "`id',lndfm2," %21.0g (_b[lndfm2:_cons]) "," %21.0g (_se[lndfm2:_cons]) _n
    file write pfile "`id',ll," %21.0g (e(ll)) ",0" _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
