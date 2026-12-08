*! rpathimp.ado -- pure regression-imputation path-specific effects as R's
*! paths package (and cmedR::pathimp, the book's text) computes them
* rpathimp <id> <y> <d> "<m1 m2 ...>" "<covariates>" [inter]
* Mediators in causal order (M1 first). Outcome model j: y on d, C and
* M1..Mj (with d x Mk if inter). psi(a, j, a') imputes model j at d = a,
* regresses the imputations on C among units with d == a' and averages the
* fitted values over the sample. (cmed's pathimp instead regresses them on d
* and C in the whole sample and predicts at d = a'; see the README.)
* Writes ATE, PSE_DY and PSE_DMkY (type I decomposition) under <id>.
program define rpathimp
    args id y d mvars cvars inter
    local K : word count `mvars'
    tempvar dorig
    quietly gen double `dorig' = `d'
    forvalues j = 0/`K' {
        local rhs `d' `cvars'
        local ix
        forvalues k = 1/`j' {
            local m : word `k' of `mvars'
            local rhs `rhs' `m'
            if "`inter'" != "" {
                tempvar dx`k'
                quietly gen double `dx`k'' = `d' * `m'
                local ix `ix' `k'
                local rhs `rhs' `dx`k''
            }
        }
        quietly regress `y' `rhs'
        foreach a in 0 1 {
            quietly replace `d' = `a'
            foreach k of local ix {
                local m : word `k' of `mvars'
                quietly replace `dx`k'' = `a' * `m'
            }
            tempvar yh`j'_`a'
            quietly predict double `yh`j'_`a'', xb
        }
        quietly replace `d' = `dorig'
        foreach k of local ix {
            local m : word `k' of `mvars'
            quietly replace `dx`k'' = `d' * `m'
            drop `dx`k''
        }
    }
    quietly summarize `yh0_1'
    scalar _ey1 = r(mean)
    quietly summarize `yh0_0'
    scalar _ey0 = r(mean)
    scalar _p1_0 = _ey1
    forvalues j = 1/`K' {
        quietly regress `yh`j'_1' `cvars' if `d' == 0
        tempvar f
        quietly predict double `f', xb
        quietly summarize `f'
        scalar _p1_`j' = r(mean)
        drop `f'
    }
    pnum `id' ATE _ey1-_ey0 PSE_DY _p1_`K'-_ey0
    forvalues j = `K'(-1)1 {
        local jm = `j' - 1
        pnum `id' PSE_DM`j'Y _p1_`jm'-_p1_`j'
    }
end
