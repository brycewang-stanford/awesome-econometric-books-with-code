*! pgjr.ado -- export arch, [ar()] arch(1) tarch(1) garch(1) in sp.garch(model="gjr")'s parametrisation
* sp.garch: sigma2 = omega + (alpha + gamma 1[e<0]) e^2 + beta sigma2;
* Stata: arch e^2 + tarch e^2 1[e>0]; so alpha = arch + tarch, gamma = -tarch.
program define pgjr
    args id
    file write pfile "`id',_cons," %21.0g (_b[_cons]) "," %21.0g (_se[_cons]) _n
    * every ARMA term in e(b)'s order: L.ar -> ar1, L2.ar -> ar2, L.ma -> ma1, ...
    tempname bm
    matrix `bm' = e(b)
    local names : colnames `bm'
    local eqs : coleq `bm'
    forvalues j = 1/`=colsof(`bm')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        if "`e'" == "ARMA" {
            local kind = substr("`nm'", strpos("`nm'",".")+1, .)
            local lag = cond(substr("`nm'",1,2)=="L.", "1", substr("`nm'",2,strpos("`nm'",".")-2))
            file write pfile "`id',`kind'`lag'," %21.0g (_b[ARMA:`nm']) "," %21.0g (_se[ARMA:`nm']) _n
        }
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
