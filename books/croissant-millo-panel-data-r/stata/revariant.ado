*! revariant.ado -- one-way random effects with plm's Amemiya or Nerlove
* variance components (balanced panels), by quasi-demeaning and regress.
* revariant <y> <xvars>, id(<panel var>) method(amemiya|nerlove)
* Leaves the regress of the transformed data in e() (constant named _c) and
* r(sigma2_e), r(sigma2_u), r(theta).
program define revariant, rclass
    syntax varlist(min=2), id(varname) method(string)
    gettoken y xs : varlist
    preserve
    quietly {
        xtreg `y' `xs', fe i(`id')
        tempvar n ym ew e eb a
        bysort `id': gen `n' = _N
        local T = `n'[1]
        egen long `a' = group(`id')
        summarize `a', meanonly
        local N = r(max)
        local nobs = _N
        by `id': egen double `ym' = mean(`y')
        gen double `ew' = `y' - `ym'
        local xb 0
        foreach v of local xs {
            tempvar m_`v'
            by `id': egen double `m_`v'' = mean(`v')
            replace `ew' = `ew' - _b[`v']*(`v' - `m_`v'')
            local xb `xb' + _b[`v']*`v'
        }
        tempvar ew2
        gen double `ew2' = `ew'^2
        summarize `ew2', meanonly
        local ssr = r(sum)
        if "`method'" == "amemiya" {
            summarize `y', meanonly
            local c = r(mean)
            foreach v of local xs {
                summarize `v', meanonly
                local c = `c' - _b[`v']*r(mean)
            }
            gen double `e' = `y' - `c' - (`xb')
            by `id': egen double `eb' = mean(`e')
            tempvar eb2
            gen double `eb2' = `eb'^2
            summarize `eb2', meanonly
            scalar s2e = `ssr'/(`nobs' - `N')
            scalar s2u = (`T'*r(mean) - s2e)/`T'
        }
        else if "`method'" == "nerlove" {
            tempvar al
            gen double `al' = `ym'
            foreach v of local xs {
                replace `al' = `al' - _b[`v']*`m_`v''
            }
            by `id': gen byte _first = _n == 1
            summarize `al' if _first
            scalar s2u = r(Var)
            scalar s2e = `ssr'/`nobs'
        }
        else {
            di as error "method() must be amemiya or nerlove"
            exit 198
        }
        scalar th = 1 - sqrt(s2e/(s2e + `T'*s2u))
        gen double _ty = `y' - th*`ym'
        gen double _c = 1 - th
        local tx
        foreach v of local xs {
            gen double _t_`v' = `v' - th*`m_`v''
            local tx `tx' _t_`v'
        }
    }
    regress _ty _c `tx', noconstant
    restore
    return scalar sigma2_e = s2e
    return scalar sigma2_u = s2u
    return scalar theta = th
end
