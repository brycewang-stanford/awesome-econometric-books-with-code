* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 9 --
* evaluating the propensity score model (ch09.do).
clear all
do cir_setup.do
parity_open ch09

capture program drop wauc
program define wauc, rclass
    * weighted AUC over all exposed-unexposed pairs: wauc score treat weight
    args s t w
    mata: st_numscalar("r_auc", _wauc("`s'", "`t'", "`w'"))
    return scalar auc = r_auc
end
mata:
real scalar _wauc(string scalar sv, string scalar tv, string scalar wv)
{
    real colvector s, t, w, s1, s0, w1, w0
    real matrix G, A, B
    s = st_data(., sv); t = st_data(., tv); w = st_data(., wv)
    s1 = select(s, t :== 1); s0 = select(s, t :== 0)
    w1 = select(w, t :== 1); w0 = select(w, t :== 0)
    A = J(1, rows(s0), s1)
    B = J(rows(s1), 1, s0')
    G = (A :> B) + 0.5*(A :== B)
    return((w1' * G * w0) / (sum(w1)*sum(w0)))
}
end

capture program drop kish
program define kish, rclass
    * Kish's effective sample size: kish weight [if]
    syntax varname [if]
    tempvar w2
    quietly gen double `w2' = `varlist'^2 `if'
    quietly summarize `varlist' `if'
    local s = r(sum)
    quietly summarize `w2' `if'
    return scalar ess = `s'^2/r(sum)
end

capture program drop ksgap
program define ksgap, rclass
    * largest gap between the weighted ECDFs of x in the two groups: ksgap x treat weight
    args x t w
    mata: _ksgap("`x'", "`t'", "`w'")
    return scalar x = r_x
    return scalar y0 = r_y0
    return scalar y1 = r_y1
    return scalar ks = r_ks
end
mata:
void _ksgap(string scalar xv, string scalar tv, string scalar wv)
{
    real colvector x, t, w, at, c0, c1, g
    real scalar k, i
    x = st_data(., xv); t = st_data(., tv); w = st_data(., wv)
    at = uniqrows(x)
    c0 = J(rows(at), 1, .); c1 = c0
    for (i = 1; i <= rows(at); i++) {
        c0[i] = sum(w :* (t :== 0) :* (x :<= at[i])) / sum(w :* (t :== 0))
        c1[i] = sum(w :* (t :== 1) :* (x :<= at[i])) / sum(w :* (t :== 1))
    }
    g = abs(c0 - c1)
    k = 1
    for (i = 2; i <= rows(g); i++) if (g[i] > g[k]) k = i
    st_numscalar("r_x", at[k]); st_numscalar("r_y0", c0[k])
    st_numscalar("r_y1", c1[k]); st_numscalar("r_ks", g[k])
}
end

sd 9
logit park_extra_magic_morning regular value park_close park_temperature_high
predict double ps, pr
gen double w = cond(park_extra_magic_morning, 1/ps, 1/(1 - ps))
gen double one = 1
wauc ps park_extra_magic_morning one
local a0 = r(auc)
wauc ps park_extra_magic_morning w
pnum ex9_1 observed `a0' weighted r(auc)

kish w
local e = r(ess)
kish w if park_extra_magic_morning == 0
local e0 = r(ess)
kish w if park_extra_magic_morning == 1
local e1 = r(ess)
q7 ps, p(0.01)
local lo = r(q)
q7 ps, p(0.99)
local hi = r(q)
gen double pst = min(max(ps, `lo'), `hi')
gen double wt = cond(park_extra_magic_morning, 1/pst, 1/(1 - pst))
kish wt
pnum ex9_2 all `e' unexposed `e0' exposed `e1' truncated r(ess)

ksgap park_temperature_high park_extra_magic_morning one
local out u_x `r(x)' u_y0 `r(y0)' u_y1 `r(y1)' u_ks `r(ks)'
ksgap park_temperature_high park_extra_magic_morning w
pnum ex9_3 `out' w_x r(x) w_y0 r(y0) w_y1 r(y1) w_ks r(ks)

* natural spline with 5 df: linear term plus restricted cubic spline at ns's knots
local knots
quietly summarize park_temperature_high
local knots `r(min)'
foreach p in 0.2 0.4 0.6 0.8 {
    q7 park_temperature_high, p(`p')
    local knots `knots' `r(q)'
}
quietly summarize park_temperature_high
local knots `knots' `r(max)'
mkspline h = park_temperature_high, cubic knots(`knots')
drop h1
gen double close_h = park_close/3600
logit park_extra_magic_morning regular value close_h park_temperature_high h2-h5
predict double p5, pr
gen double w5 = cond(park_extra_magic_morning, 1/p5, 1/(1 - p5))
kish w5
local e = r(ess)
quietly summarize w5
pnum ex9_4 ess `e' sum r(sum) max r(max)

gen double close2 = close_h^2
logit park_extra_magic_morning regular value close_h park_temperature_high h2-h5 close2 ///
    c.regular#c.close_h c.value#c.close_h c.regular#c.park_temperature_high ///
    c.value#c.park_temperature_high c.close_h#c.park_temperature_high
predict double pi, pr
gen double wi = cond(park_extra_magic_morning, 1/pi, 1/(1 - pi))
kish wi
local e = r(ess)
quietly summarize wi
pnum ex9_5 ess `e' sum r(sum) max r(max)

* 1:1 matching on the score within shrinking calipers
quietly summarize ps
local sdps = r(sd)
local out
local j 0
foreach c in 0.25 0.1 0.05 0.025 0.01 {
    local ++j
    capture drop m
    nnround park_extra_magic_morning ps, ratio(1) caliper(`=`c'*`sdps'') generate(m)
    quietly count if m == 1
    local n = r(N)
    quietly summarize park_temperature_high if m == 1 & park_extra_magic_morning == 1
    local m1 = r(mean)
    quietly summarize park_temperature_high if m == 1 & park_extra_magic_morning == 0
    local out `out' n`j' `n' diff`j' `=`m1' - r(mean)'
}
pnum ex9_6 `out'

parity_close
