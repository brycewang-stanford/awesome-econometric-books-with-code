* Ding, Chapter 19 -- Stata reference run. senmw(method = "t") for matched
* pairs is written out in Mata: statistic sum(d), worst-case expectation
* sum|d| (G - 1)/(G + 1), variance sum d^2 4G/(1 + G)^2, upper p-value.
clear all
do dn_setup.do
parity_open ch19
set seed 19
mata:
real rowvector senmw_t(real colvector d, real rowvector G)
{
    real rowvector p
    real scalar k
    p = J(1, cols(G), .)
    for (k = 1; k <= cols(G); k++) {
        p[k] = 1 - normal((sum(d) - sum(abs(d)) * (G[k] - 1) / (G[k] + 1)) /
                           sqrt(sum(d:^2) * 4 * G[k] / (1 + G[k])^2))
    }
    return(p)
}
real scalar gstar(real rowvector p, real rowvector G)
{
    return(G[selectindex(p :>= 0.05)[1]])
}
end

use "$dd/cps1re74.dta", clear
generate double u74 = re74 == 0
generate double u75 = re75 == 0
local xs age educ black hispan married nodegree re74 re75 u74 u75
teffects nnmatch (re78 `xs') (treat), atet metric(ivariance) vce(iid)
scalar s_iid = _se[ATET:r1vs0.treat]
teffects nnmatch (re78 `xs') (treat), atet metric(ivariance) generate(nn)
pnum sec19_3_match est _b[ATET:r1vs0.treat] se _se[ATET:r1vs0.treat] se_iid scalar(s_iid)
preserve
teffects nnmatch (re78 `xs') (treat), atet metric(ivariance) biasadj(`xs') vce(iid)
scalar s_iid = _se[ATET:r1vs0.treat]
teffects nnmatch (re78 `xs') (treat), atet metric(ivariance) biasadj(`xs')
pnum sec19_3_match_adj est _b[ATET:r1vs0.treat] se _se[ATET:r1vs0.treat] se_iid scalar(s_iid)
restore

* pair differences
generate long obs = _n
tempfile full
save `full'
keep if treat == 1
keep obs nn* re78
reshape long nn, i(obs) j(k)
drop if missing(nn)
rename re78 yt
rename obs obs_t
rename nn obs
merge m:1 obs using `full', keep(match) keepusing(re78) nogenerate
generate double d = yt - re78
display "pairs: " _N
mata: d = st_data(., "d")
mata: G = round(1 :+ (0..400) :* 0.001, 0.001)
mata: p = senmw_t(d, G); st_numscalar("gs", gstar(p, G))
mata: st_numscalar("p1", p[1]); st_numscalar("p11", p[101]); st_numscalar("p13", p[301])
pnum sec19_3_sens gammastar gs p1 p1 p1_1 p11 p1_3 p13

* Monte Carlo null distributions, 10,000 draws each
mata: tobs = sum((d :>= 0) :* abs(d))
foreach g in 1.0 1.1 1.3 {
    mata: nul = (runiform(10000, rows(d)) :< `g' / (1 + `g')) * abs(d)
    mata: st_numscalar("pmc", mean(nul :>= tobs))
    local tag = subinstr("`g'", ".", "_", .)
    psc sec19_3_frt_g`tag' pmc
}

* erpcp and lead250
use "$dd/erpcp.dta", clear
mata: d = st_data(., "treated") - st_data(., "control"); G = round(1 :+ (0..800) :* 0.005, 0.001)
mata: p = senmw_t(d, G); st_numscalar("gs", gstar(p, G)); st_numscalar("p1", p[1])
pnum sec19_3_erpcp gammastar gs p1 p1
use "$dd/lead250.dta", clear
mata: d = st_data(., "treated") - st_data(., "control"); G = round(1 :+ (0..1500) :* 0.001, 0.001)
mata: p = senmw_t(d, G); st_numscalar("gs", gstar(p, G)); st_numscalar("p1", p[1])
pnum sec19_3_lead250 gammastar gs p1 p1
parity_close
