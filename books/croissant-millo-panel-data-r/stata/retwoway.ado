*! retwoway.ado -- two-way random effects with plm's Swamy-Arora, Amemiya,
* Wallace-Hussain or Nerlove variance components (balanced panels), by
* quasi-demeaning and regress.
* retwoway <y> <xvars>, id(<panel var>) time(<time var>) method(swar|amemiya|walhus|nerlove)
* Leaves the regress of the transformed data in e() (constant named _c) and
* r(s2_idios), r(s2_id), r(s2_time), r(theta_id), r(theta_time), r(theta_total).
* The quadratic forms and their divisors are plm's ercomp() for a balanced
* two-way panel (dfcor 2 for swar, 1 for the others):
*   swar:    two-way within residuals / (O - N - T + 1 - K); between-unit and
*            between-period regressions, divisors N - K - 1 and T - K - 1;
*   amemiya: two-way within residuals with the overall intercept, divisors
*            O - N - T + 1, N and T;
*   walhus:  OLS residuals, divisors O - N - T + 1, N and T;
*   nerlove: two-way within SSR / O; the variances (divisors N - 1, T - 1)
*            of the unit and period effects.
program define retwoway, rclass
    syntax varlist(min=2), id(varname) time(varname) method(string)
    gettoken y xs : varlist
    local K : word count `xs'
    preserve
    quietly {
        tempvar a b fi ft
        egen long `a' = group(`id')
        egen long `b' = group(`time')
        summarize `a', meanonly
        local N = r(max)
        summarize `b', meanonly
        local T = r(max)
        local O = _N
        if `O' != `N'*`T' {
            di as error "retwoway: balanced panels only"
            exit 459
        }
        bysort `a' (`b'): gen byte `fi' = _n == 1
        bysort `b' (`a'): gen byte `ft' = _n == 1
        * unit means, period means, overall means and two-way within transforms
        foreach v in `y' `xs' {
            tempvar mi_`v' mt_`v' w_`v'
            bysort `a': egen double `mi_`v'' = mean(`v')
            bysort `b': egen double `mt_`v'' = mean(`v')
            summarize `v', meanonly
            scalar mm_`v' = r(mean)
            gen double `w_`v'' = `v' - `mi_`v'' - `mt_`v'' + mm_`v'
        }
        local wx
        foreach v of local xs {
            local wx `wx' `w_`v''
        }
        regress `w_`y'' `wx', noconstant
        tempvar ew ew2
        predict double `ew', resid
        gen double `ew2' = `ew'^2
        summarize `ew2', meanonly
        local q1 = r(sum)
        local k = 0
        foreach v of local xs {
            local ++k
            scalar bw`k' = _b[`w_`v'']
        }
        local NTS = `N' + `T' - 1
        if "`method'" == "swar" {
            scalar s2nu = `q1'/(`O' - `NTS' - `K')
            local mx
            foreach v of local xs {
                local mx `mx' `mi_`v''
            }
            regress `mi_`y'' `mx' if `fi'
            tempvar ri ri2
            predict double `ri' if `fi', resid
            gen double `ri2' = `ri'^2
            summarize `ri2', meanonly
            scalar s2id = (`T'*r(sum)/(`N' - `K' - 1) - s2nu)/`T'
            local mx
            foreach v of local xs {
                local mx `mx' `mt_`v''
            }
            regress `mt_`y'' `mx' if `ft'
            tempvar rt rt2
            predict double `rt' if `ft', resid
            gen double `rt2' = `rt'^2
            summarize `rt2', meanonly
            scalar s2ti = (`N'*r(sum)/(`T' - `K' - 1) - s2nu)/`N'
        }
        else if "`method'" == "amemiya" | "`method'" == "walhus" {
            tempvar e
            if "`method'" == "amemiya" {
                * pooled residuals of the within estimates, overall intercept
                gen double `e' = `y' - mm_`y'
                local k = 0
                foreach v of local xs {
                    local ++k
                    replace `e' = `e' - bw`k'*(`v' - mm_`v')
                }
                scalar s2nu = `q1'/(`O' - `NTS')
            }
            else {
                regress `y' `xs'
                predict double `e', resid
                tempvar emi emt we we2
                bysort `a': egen double `emi' = mean(`e')
                bysort `b': egen double `emt' = mean(`e')
                summarize `e', meanonly
                gen double `we' = `e' - `emi' - `emt' + r(mean)
                gen double `we2' = `we'^2
                summarize `we2', meanonly
                scalar s2nu = r(sum)/(`O' - `NTS')
            }
            tempvar ei et ei2 et2
            bysort `a': egen double `ei' = mean(`e')
            bysort `b': egen double `et' = mean(`e')
            gen double `ei2' = `ei'^2
            gen double `et2' = `et'^2
            summarize `ei2' if `fi', meanonly
            scalar s2id = (`T'*r(sum)/`N' - s2nu)/`T'
            summarize `et2' if `ft', meanonly
            scalar s2ti = (`N'*r(sum)/`T' - s2nu)/`N'
        }
        else if "`method'" == "nerlove" {
            scalar s2nu = `q1'/`O'
            tempvar ai at
            gen double `ai' = `mi_`y''
            gen double `at' = `mt_`y''
            local k = 0
            foreach v of local xs {
                local ++k
                replace `ai' = `ai' - bw`k'*`mi_`v''
                replace `at' = `at' - bw`k'*`mt_`v''
            }
            summarize `ai' if `fi'
            scalar s2id = r(Var)
            summarize `at' if `ft'
            scalar s2ti = r(Var)
        }
        else {
            di as error "method() must be swar, amemiya, walhus or nerlove"
            exit 198
        }
        scalar th1 = 1 - (1 + `T'*s2id/s2nu)^(-0.5)
        scalar th2 = 1 - (1 + `N'*s2ti/s2nu)^(-0.5)
        scalar th3 = th1 + th2 - 1 + (1 + `N'*s2ti/s2nu + `T'*s2id/s2nu)^(-0.5)
        gen double _ty = `y' - th1*`mi_`y'' - th2*`mt_`y'' + th3*mm_`y'
        gen double _c = 1 - th1 - th2 + th3
        local tx
        foreach v of local xs {
            gen double _t_`v' = `v' - th1*`mi_`v'' - th2*`mt_`v'' + th3*mm_`v'
            local tx `tx' _t_`v'
        }
    }
    regress _ty _c `tx', noconstant
    restore
    return scalar s2_idios = s2nu
    return scalar s2_id = s2id
    return scalar s2_time = s2ti
    return scalar theta_id = th1
    return scalar theta_time = th2
    return scalar theta_total = th3
end
