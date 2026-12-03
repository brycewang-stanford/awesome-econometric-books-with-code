* Hansen, Probability and Statistics for Economists, Chapter 17 (ch17.do):
* histograms and kernel density estimates of Figures 17.1, 17.3, 17.5, 17.6.
clear all
do hps_setup.do
parity_open ch17

cpsload
keep if race == 4 & female == 1
local n = _N

* Figure 17.1: right-closed bins, as R's hist
forvalues j = 1/6 {
    quietly count if wage > 10*(`j'-1) & wage <= 10*`j' | (`j' == 1 & wage == 0)
    pnum ex17_1_hist10 f`j' r(N)/(`n'*10)
}
forvalues j = 1/60 {
    quietly count if wage > `j'-1 & wage <= `j' | (`j' == 1 & wage == 0)
    pnum ex17_1_hist1 f`j' r(N)/`n'
}

* Figure 17.5: bandwidths
quietly summarize wage
local s1 = r(sd)
pq7 wage 0.75
local q3 = r(q)
pq7 wage 0.25
local iqr = `q3' - r(q)
local n15 = `n'^(1/5)
local s = min(`s1', `iqr'/1.34)
local b1 = 1.06*`s1'/`n15'
local b2 = 0.9*`s'/`n15'
pnum ex17_5_bw n15 `n15' sd `s1' iqr `iqr' s `s' b_gauss `b1' b_rot `b2'

* Sheather-Jones bandwidth (R's bw.SJ, method "ste"), solved exactly:
* Stata has no selector, so Mata sums over all pairs (R bins them) and
* bisects to 1e-14 (R's uniroot stops at 0.1*lower)
local scale = min(`s1', `iqr'/1.349)
mata:
real scalar sj_phi(real colvector x, real scalar h, real scalar ord)
{
    real scalar n, i, s
    real colvector d
    n = rows(x)
    s = 0
    for (i = 1; i < n; i++) {
        d = ((x[|i+1 \ n|] :- x[i])/h):^2
        if (ord == 4) s = s + sum(exp(-d/2):*(d:^2 - 6*d :+ 3))
        else s = s + sum(exp(-d/2):*(d:^3 - 15*d:^2 + 45*d :- 15))
    }
    if (ord == 4) return((2*s + 3*n)/(n*(n-1)*h^5*sqrt(2*pi())))
    return((2*s - 15*n)/(n*(n-1)*h^7*sqrt(2*pi())))
}
x = st_data(., "wage")
n = rows(x)
scale = strtoreal(st_local("scale"))
a = 1.24*scale*n^(-1/7)
b = 1.23*scale*n^(-1/9)
c1 = 1/(2*sqrt(pi())*n)
alph2 = 1.357*(sj_phi(x, a, 4)/(-sj_phi(x, b, 6)))^(1/7)
hi = 1.144*scale*n^(-1/5)
lo = 0.1*hi
flo = (c1/sj_phi(x, alph2*lo^(5/7), 4))^(1/5) - lo
for (it = 1; it <= 200 & hi - lo > 1e-14*hi; it++) {
    m = (lo + hi)/2
    fm = (c1/sj_phi(x, alph2*m^(5/7), 4))^(1/5) - m
    if (sign(fm) == sign(flo)) {
        lo = m
        flo = fm
    }
    else hi = m
}
st_numscalar("bsj", (lo + hi)/2)
end
local b3 = bsj
pnum ex17_5_sj_bw b_sj `b3'

matrix PTS = (0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60)
kdat wage, bw(`b1') kernel(gaussian) at(PTS) gen(D)
pvec ex17_5_gauss f D
kdat wage, bw(`b2') kernel(gaussian) at(PTS) gen(D)
pvec ex17_5_rot f D
kdat wage, bw(`b3') kernel(gaussian) at(PTS) gen(D)
pvec ex17_5_sj f D

* Figure 17.6: kernels at the Sheather-Jones bandwidth
kdat wage, bw(`b3') kernel(rectangular) at(PTS) gen(D)
pvec ex17_6_rect f D
kdat wage, bw(`b3') kernel(epanechnikov) at(PTS) gen(D)
pvec ex17_6_epan f D

parity_close
