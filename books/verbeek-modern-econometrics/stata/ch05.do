* Verbeek, A Guide to Modern Econometrics, Chapter 5 (ch05.do).
clear all
do vb_setup.do
parity_open ch05

* Tables 5.1-5.3: returns to schooling
use "$dta/schooling.dta", clear
generate double exp76sq = exp76^2
generate double age76sq = age76^2
regress lwage76 ed76 exp76 exp76sq black smsa76 south76
pex ex5_1
regress ed76 age76 age76sq black smsa76 south76 nearc4
pex ex5_2
* exp76 = age76 - ed76 - 6 exactly: perfect skips the collinearity check across
* regressors and instruments, which would drop the excluded instrument age76
ivregress 2sls lwage76 (ed76 exp76 exp76sq = age76 age76sq nearc4) black smsa76 south76, small perfect
pex ex5_3
ivregress 2sls lwage76 (ed76 = age76 age76sq nearc4) exp76 exp76sq black smsa76 south76, small perfect
pex ex5_3_ed

* Table 5.7: consumption-based asset pricing model, iterated GMM
use "$dta/pricing.dta", clear
local eqs (eq0: {delta}*cons^(-{gamma})*(1+rf) - 1)
forvalues j = 1/10 {
    local eqs `eqs' (eq`j': {delta}*cons^(-{gamma})*(r`j'-rf))
}
gmm `eqs', igmm from(delta 1 gamma 5) winitial(identity) wmatrix(robust) vce(robust) ///
    igmmiterate(1000) igmmeps(1e-12) igmmweps(1e-12) tolerance(1e-12)
pall ex5_7_igmm
estat overid
psc ex5_7_igmm_j r(J)
matrix bi = e(b)

* Continuously updated GMM: Mata optimize() on n gbar' S(theta)^-1 gbar
generate double rf1 = 1 + rf
forvalues j = 1/10 {
    generate double x`j' = r`j' - rf
}
mata:
void cue_g(real rowvector th, real matrix P, real matrix G)
{
    real colvector m
    m = th[1] :* P[,1]:^(-th[2])
    G = (m :* P[,2] :- 1, m :* P[|1,3 \ .,12|])
}
void cue_crit(real scalar todo, real rowvector th, real matrix P, real scalar f, g, H)
{
    real matrix G
    real colvector gb
    real scalar n
    cue_g(th, P, G)
    n = rows(G)
    gb = (colsum(G) / n)'
    f = n * gb' * invsym(G'G / n) * gb
}
P = st_data(., ("cons", "rf1", "x1", "x2", "x3", "x4", "x5", "x6", "x7", "x8", "x9", "x10"))
S = optimize_init()
optimize_init_evaluator(S, &cue_crit())
optimize_init_which(S, "min")
optimize_init_argument(S, 1, P)
optimize_init_params(S, st_matrix("bi"))
optimize_init_technique(S, "nr")
optimize_init_conv_ptol(S, 1e-13)
optimize_init_conv_vtol(S, 1e-15)
optimize_init_conv_nrtol(S, 1e-12)
optimize_init_tracelevel(S, "none")
th = optimize(S)
J = optimize_result_value(S)
G = .; Gp = .; Gm = .
cue_g(th, P, G)
n = rows(G)
Sm = G'G / n
D = J(cols(G), 2, .)
for (k = 1; k <= 2; k++) {
    h = 1e-6 * max((abs(th[k]), 1))
    tp = th; tp[k] = tp[k] + h
    tm = th; tm[k] = tm[k] - h
    cue_g(tp, P, Gp)
    cue_g(tm, P, Gm)
    D[., k] = ((colsum(Gp) - colsum(Gm)) / n / (2 * h))'
}
V = invsym(D' * invsym(Sm) * D) / n
st_numscalar("cue_d", th[1]); st_numscalar("cue_g", th[2])
st_numscalar("cue_sd", sqrt(V[1,1])); st_numscalar("cue_sg", sqrt(V[2,2]))
st_numscalar("cue_j", J)
end
file write pfile "ex5_7_cue,delta," %21.0g (cue_d) "," %21.0g (cue_sd) _n
file write pfile "ex5_7_cue,gamma," %21.0g (cue_g) "," %21.0g (cue_sg) _n
file write pfile "ex5_7_cue,_N," %21.0g (_N) "," _n
psc ex5_7_cue_j cue_j

parity_close
