* Brooks, Chapter 25 -- value at risk (ch25.do)
clear all
do bf_setup.do
parity_open ch25
use "$bf/sp500.dta", clear
gen double ret = ln(sp500/sp500[_n-1])
drop in 1
quietly summarize ret
local N = r(N)
local m = r(mean)
local s = r(sd)*sqrt((r(N)-1)/r(N))
pnum sec25_1_normal mean `m' sd `s' var90 invnormal(0.10)*`s'+`m' var95 invnormal(0.05)*`s'+`m' var99 invnormal(0.01)*`s'+`m'
* pandas' quantile: linear interpolation between order statistics
sort ret
foreach c in 90 95 99 {
    local h = (_N - 1) * (100 - `c') / 100
    local lo = floor(`h') + 1
    local fr = `h' - floor(`h')
    pnum sec25_2_historical var`c' ret[`lo']+`fr'*(ret[`lo'+1]-ret[`lo'])
}
* Hill estimator as in the guide
preserve
keep if ret <= -0.025
sort ret
local n = _N
gen double lr = ln(-ret[1]) - ln(-ret)
quietly summarize lr
local xi = r(sum)/(`n' - 1)
gen double vh = ret*(`N'/`n'*0.01)^(-`xi') if _n > 1
quietly summarize vh, detail
pnum sec25_3_hill n `n' xi `xi' first vh[2] median r(p50) last vh[_N]
* Hill (1975) with k = n - 1: xi = mean(ln X(1..k)) - ln X(k+1), X = -ret sorted from the largest loss
local k = `n' - 1
gen double lx = ln(-ret) - ln(-ret[_N]) if _n <= `k'
quietly summarize lx
local xs = r(sum)/`k'
pnum sec25_3_hill_std xi `xs' se `xs'/sqrt(`k') threshold -ret[_N]
* GPD by maximum likelihood
gen double y = -0.025 - ret
mlexp (-ln({scale}) - (1 + 1/{shape})*ln(1 + {shape}*y/{scale})), from(scale=0.01 shape=0.2) ///
    technique(nr) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14)
local sh = _b[/shape]
local sc = _b[/scale]
pnum sec25_4_gpd shape `sh' scale `sc' ll e(ll) var -0.025+`sc'/`sh'*((`N'/`n'*0.01)^`sh'-1)
pnum sec25_4_gpd_se shape _se[/shape] scale _se[/scale]
restore
parity_close
