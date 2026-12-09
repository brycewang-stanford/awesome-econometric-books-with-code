* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 19 (ch19.do).
do rd_setup.do
parity_open ch19

* metasims <method>: in memory sim est se tgt; leaves scalars md_* (normal-based tests and CIs)
capture program drop metasims
program define metasims
    args method
    quietly summarize sim, meanonly
    local S = r(max)
    matrix R = J(`S', 4, .)
    forvalues s = 1/`S' {
        preserve
        quietly keep if sim == `s'
        local t = tgt[1]
        quietly meta set est se
        if "`method'" == "reml" {
            quietly meta summarize, random(reml)
            local tau2 = r(tau2)
        }
        else {
            quietly meta summarize, common
            local tau2 = 0
        }
        matrix R[`s', 1] = (r(theta), r(se), `tau2', `t')
        restore
    }
    mata: _metasims("R")
end

mata:
void _metasims(string scalar name)
{
    real matrix R
    real colvector e, z, lo, hi
    R = st_matrix(name)
    e = R[., 1] - R[., 4]
    z = invnormal(.975)
    lo = R[., 1] - z * R[., 2]
    hi = R[., 1] + z * R[., 2]
    st_numscalar("md_bias", mean(e))
    st_numscalar("md_rmse", sqrt(mean(e:^2)))
    st_numscalar("md_power", mean(2 * normal(-abs(R[., 1] :/ R[., 2])) :<= .05))
    st_numscalar("md_cov", mean((lo :<= R[., 4]) :& (R[., 4] :<= hi)))
    st_numscalar("md_mse", mean(R[., 2]))
    st_numscalar("md_mest", mean(R[., 1]))
    st_numscalar("md_tau2", mean(R[., 3]))
}
end

* Declaration 19.2: structural bargaining model, maximum likelihood (mlexp, OIM s.e.)
import delimited using "$sim/d19_2.csv", clear asdouble
* the equilibrium offer m = z*d + (1-z)*(1-d); start values k = 2, d = 0.5, a = 0.5 as in the book
local llf "ln({a=.5}*betaden({k=2}*.75,{k}*.25,y) + (1-{a})*betaden({k}*(z*{d=.5}+(1-z)*(1-{d})),{k}*(1-z*{d}-(1-z)*(1-{d})),y))"
mlexp (`llf') if sim == 1, iterate(100)
foreach p in k d a {
    file write pfile "ex19_2,`p'," %21.0g (_b[/`p']) "," %21.0g (_se[/`p']) _n
}
file write pfile "ex19_2,_N," %21.0g (e(N)) "," _n
foreach p in k d a {
    pdiag ex19_2_`p'_diag, cmd(mlexp (`llf')) term(/`p') inq(inq_`p')
}

* Declaration 19.3: REML and fixed-effects meta-analysis of 200 studies
foreach t in 0 1 {
    import delimited using "$sim/d19_3_tau`t'.csv", clear asdouble
    rename (estimate std_error) (est se)
    generate double tgt = 0.2
    foreach m in reml fe {
        metasims `m'
        pnum ex19_3_tau`t'_`m' bias md_bias rmse md_rmse power md_power coverage md_cov mean_se md_mse mean_est md_mest mean_tau2 md_tau2
    }
}
quietly keep if sim == 1
meta set est se
meta summarize, random(reml)
file write pfile "ex19_3,mu," %21.0g (r(theta)) "," %21.0g (r(se)) _n
file write pfile "ex19_3,tau2," %21.0g (r(tau2)) ",0" _n

* Declaration 19.4: five site regressions (HC2), then REML
foreach c in high low {
    import delimited using "$sim/d19_4_`c'.csv", clear asdouble
    quietly summarize sim, meanonly
    local S = r(max)
    matrix E = J(`S' * 5, 5, .)
    local i = 0
    forvalues s = 1/`S' {
        quietly summarize inq_impl if sim == `s', meanonly
        local qi = r(mean)
        quietly summarize inq_common if sim == `s', meanonly
        local qc = r(mean)
        forvalues j = 1/5 {
            local ++i
            quietly regress y z if sim == `s' & site == `j', vce(hc2)
            matrix E[`i', 1] = (`s', _b[z], _se[z], `qi', `qc')
        }
    }
    clear
    svmat double E
    rename (E1 E2 E3 E4 E5) (sim est se inq_impl inq_common)
    foreach q in impl common {
        capture drop tgt
        generate double tgt = inq_`q'
        metasims reml
        pnum ex19_4_`c'_`q' bias md_bias rmse md_rmse coverage md_cov mean_est md_mest mean_se md_mse
    }
}

parity_close
