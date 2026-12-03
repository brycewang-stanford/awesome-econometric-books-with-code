* Croissant, Microeconometrics with R, Chapter 5 (ch05.do).
clear all
do mx_setup.do
parity_open ch05

* 5.1
use "$mx/cartels.dta", clear
quietly summarize ncaught
pnum sec5_1_cartels m r(mean) v r(Var) theta r(sum)/r(N)
local N = r(N)
local m = r(mean)
local v = r(Var)*(r(N)-1)/r(N)
pnum sec5_2_se_poisson info sqrt(`m'/`N') gradient sqrt(`m'^2/`v'/`N') hessian sqrt(`m'/`N') sandwich sqrt(`v'/`N')
use "$mx/oil.dta", clear
quietly summarize dur
pnum sec5_1_oil m r(mean) s r(sd) theta r(N)/r(sum)
local N = r(N)
local m = r(mean)
local v = r(Var)*(r(N)-1)/r(N)
pnum sec5_2_se_exp info sqrt(1/(`N'*`m'^2)) gradient sqrt(1/(`N'*`v')) hessian sqrt(1/(`N'*`m'^2)) sandwich sqrt(`v'/(`N'*`m'^4))

* 5.2.4 exponential regression: ln L = -z'g - exp(-z'g) y
gen double ly = log(dur)
quietly regress ly p98 varp98
matrix b0 = e(b)
mlexp (-{xb: p98 varp98 _cons} - exp(-1*{xb:})*dur)
pex sec5_2_expreg
pex sec5_2_expreg_hess
matrix b = e(b)
local N = e(N)
matrix accum ZZ = p98 varp98
matrix Vi = invsym(ZZ)
matrix colnames Vi = xb:p98 xb:varp98 xb:_cons
matrix rownames Vi = xb:p98 xb:varp98 xb:_cons
mlexp (-{xb: p98 varp98 _cons} - exp(-1*{xb:})*dur), vce(robust)
matrix Vs = e(V)*(`N'-1)/`N'
mlexp (-{xb: p98 varp98 _cons} - exp(-1*{xb:})*dur), vce(opg)
pex sec5_2_expreg_opg
epost b Vi `N'
pex sec5_2_expreg_info
epost b Vs `N'
pex sec5_2_expreg_sand

* 5.3 generalized production function
use "$mx/apples.dta", clear
keep if year == 1986
gen double y = apples + otherprod
gen double k = capital
gen double l = labor
gen double m = materials
foreach v in y k l m {
    quietly summarize `v'
    replace `v' = `v'/r(mean)
    gen double l`v' = log(`v')
}
gen double lkm = lk - lm
gen double llm = ll - lm
gen double lym = ly - lm
quietly summarize ly
scalar sumly = r(sum)
regress ly lk ll lm
pex sec5_3_cobb_douglas
pnum sec5_3_loglik lnl_log e(ll) lnl_y e(ll)-sumly
matrix bcd = (_b[lk], _b[ll], _b[lm], _b[_cons], 0, sqrt(e(rss)/e(N)))
matrix colnames bcd = xb:lk xb:ll xb:lm xb:_cons lambda:_cons sigma:_cons
regress lym lkm llm lm
pex sec5_3_cd_repar
matrix bst = (_b[lkm], _b[llm], _b[lm], _b[_cons], 0, sqrt(e(rss)/e(N)))
matrix colnames bst = xb:lkm xb:llm xb:lm xb:_cons lambda:_cons sigma:_cons
local N = e(N)

* repar: ln y - ln m + lambda y = b0 + bk ln(k/m) + bl ln(l/m) + bm ln m + e
mlexp (-ln({sigma}) + ln(1 + {lambda}*y) - ln(y) + lnnormalden((ln(y) + {lambda}*y - {xb: lkm llm lm _cons} - lm)/{sigma})), from(bst)
pterms sec5_3_gpf _cons xb:_cons lk xb:lkm ll xb:llm lm xb:lm lam lambda:_cons sig sigma:_cons
scalar ll_gpf = e(ll)
scalar bm = _b[xb:lm]
scalar lam = _b[lambda:_cons]
quietly summarize y, detail
pnum sec5_3_elast min (bm+1)/(1+lam*r(min)) median (bm+1)/(1+lam*r(p50)) max (bm+1)/(1+lam*r(max))
test (_b[xb:lm] = 0) (_b[lambda:_cons] = 0)
scalar wald = r(chi2)
matrix thg = (_b[xb:_cons] \ _b[xb:lkm] \ _b[xb:llm] \ _b[xb:lm] \ _b[lambda:_cons] \ _b[sigma:_cons])
mlexp (-ln({sigma}) + ln(1 + {lambda}*y) - ln(y) + lnnormalden((ln(y) + {lambda}*y - {xb: lk ll lm _cons})/{sigma})), from(bcd)
pterms sec5_3_gpf2 _cons xb:_cons lk xb:lk ll xb:ll lm xb:lm lam lambda:_cons sig sigma:_cons
scalar ll_gpf2 = e(ll)
test (_b[xb:lk] + _b[xb:ll] + _b[xb:lm] = 1) (_b[lambda:_cons] = 0)
scalar wald2 = r(chi2)
test (_b[xb:lk] = 0) (_b[xb:ll] = 0) (_b[xb:lm] = 0) (_b[lambda:_cons] = 0)
scalar W0 = r(chi2)

* score tests at the constrained (CRS, lambda = 0) estimates, in Mata
quietly regress lym lkm llm
scalar ll_crs = e(ll) - sumly
mata:
y = st_data(., "y"); lk = st_data(., "lk"); ll = st_data(., "ll"); lm = st_data(., "lm")
n = rows(y)
real colvector zr(real colvector th, real colvector y, real matrix Z0, real scalar repar,
                  G, H, eps)
{
    real matrix Z
    real colvector mu, l
    real scalar lam, s
    Z = Z0
    if (repar) {
        Z[., 2] = Z[., 2] - Z[., 4]
        Z[., 3] = Z[., 3] - Z[., 4]
    }
    lam = th[5]
    s = th[6]
    mu = Z*th[1::4]
    if (repar) mu = mu + Z[., 4]
    eps = ln(y) + lam*y - mu
    l = -ln(s) :+ ln(1 :+ lam*y) - ln(y) + lnnormalden(eps/s)
    G = (eps/s^2):*Z, y:/(1 :+ lam*y) - eps/s^2:*y, -1/s :+ eps:^2/s^3
    H = J(6, 6, 0)
    H[1::4, 1::4] = -cross(Z, Z)/s^2
    H[1::4, 5] = colsum(Z:*y)'/s^2
    H[1::4, 6] = -2/s^3*colsum(Z:*eps)'
    H[5, 5] = -sum(y:^2:/(1 :+ lam*y):^2 + y:^2/s^2)
    H[5, 6] = 2/s^3*sum(eps:*y)
    H[6, 6] = rows(y)/s^2 - 3/s^4*sum(eps:^2)
    H = makesymmetric(H')
    return(l)
}
G = H = eps = G0 = H0 = e0 = .
Z0 = J(n, 1, 1), lk, ll, lm
end
quietly regress lym lkm llm
mata: thc = (st_matrix("e(b)")[3] \ st_matrix("e(b)")[1] \ st_matrix("e(b)")[2] \ 0 \ 0 \ sqrt(st_numscalar("e(rss)")/n))
mata: l = zr(thc, y, Z0, 1, G, H, eps); gc = colsum(G)'
mata: st_numscalar("lm_h", gc'*luinv(-H)*gc); st_numscalar("lm_g", gc'*luinv(cross(G, G))*gc)
pnum sec5_3_tests wald wald wald2 wald2 lr 2*(ll_gpf-ll_crs) lm_h lm_h lm_g lm_g

* null model and pseudo-R2
mata: ac = mean(ln(y)); sc = sqrt(mean((ln(y) :- ac):^2)); l0 = zr((ac \ 0 \ 0 \ 0 \ 0 \ sc), y, Z0, 0, G0, H0, e0)
mata: g0 = colsum(G0)'; st_numscalar("lnl0", sum(l0)); st_numscalar("LM0", g0'*luinv(cross(G0, G0))*g0)
scalar LR0 = 2*(ll_gpf2 - lnl0)
pnum sec5_3_r2 W0 W0 LR0 LR0 LM0 LM0 r2_w W0/(`N'+W0) r2_lr 1-exp(-LR0/`N') r2_lm LM0/`N'

* conditional moment test of normality at the GPF estimates
mata:
th = st_matrix("thg")
l = zr(th, y, Z0, 1, G, H, eps)
s = th[6]
Zr = Z0; Zr[., 2] = Zr[., 2] - Zr[., 4]; Zr[., 3] = Zr[., 3] - Zr[., 4]
M = eps:^3, eps:^4 :- 3*s^4
m = colsum(M)'
W = (-3*colsum(eps:^2:*Zr)' \ 3*sum(eps:^2:*y) \ 0), (-4*colsum(eps:^3:*Zr)' \ 4*sum(eps:^3:*y) \ -12*s^3)
A1 = M - G*luinv(H)*W
A2 = M - G*luinv(cross(G, G))*cross(G, M)
st_numscalar("cm1", m'*luinv(cross(A1, A1))*m)
st_numscalar("cm2", m'*luinv(cross(A2, A2))*m)
end
pnum sec5_3_cmtest cm1 cm1 cm2 cm2

parity_close
