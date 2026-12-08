* Gerber and Green, Field Experiments, Chapter 9 (ch09.do).
* Equation 9.19 is the authors' do-file
* (original/GerberGreenBook_Chapter9_Equation_9_19.do) with the exports
* added. Run ../ch09_heterogeneity.py first: it writes the permutation draws.
clear all
do gg_setup.do
parity_open ch09

* Figure 9.1
use "$data/GerberGreenBook_Chapter9_Data_Figure_9_1.dta", clear
gen double Z = (school_treatment - 1) / 4
quietly summarize parent_literacy_index, detail
gen double X = parent_literacy_index > r(p50)
gen double Y = change
gen double ZX = Z * X
gen long id = _n
foreach z in 0 1 {
    quietly summarize Y if Z == `z'
    local m`z' = r(mean)
    local v`z' = r(Var)
    foreach x in 0 1 {
        quietly summarize Y if Z == `z' & X == `x'
        local m`z'`x' = r(mean)
    }
}
local ate = `m1' - `m0'
local c0 = `m10' - `m00'
local c1 = `m11' - `m01'
pnum ex9_1_cate ate `ate' cate0 `c0' cate1 `c1' diff `c1'-`c0' dvar `v1'-`v0'
regress Y Z X ZX
pex ex9_1_reg
test ZX
psc ex9_1_ftest r(F)
mata:
y = st_data(., "Y"); z = st_data(., "Z"); x = st_data(., "X")
ate = strtoreal(st_local("ate"))
ya = y - ate * z
real scalar ssr(real colvector yy, real matrix X) {
    real colvector e
    e = yy - X * (invsym(X' * X) * (X' * yy))
    return(e' * e)
}
real rowvector stats(real colvector ya, real colvector d, real colvector x, real scalar ate) {
    real colvector yy
    real scalar s1, s2, n, F, dif, dv
    n = rows(d)
    yy = ya + ate * d
    s1 = ssr(yy, (J(n, 1, 1), x, d, d :* x))
    s2 = ssr(yy, (J(n, 1, 1), x, d))
    F = (s2 - s1) / (s1 / (n - 4))
    dif = (mean(select(yy, x :* d)) - mean(select(yy, x :* (1 :- d)))) - (mean(select(yy, (1 :- x) :* d)) - mean(select(yy, (1 :- x) :* (1 :- d))))
    dv = variance(select(ya :+ ate, d)) - variance(select(ya, 1 :- d))
    return((F, dif, dv))
}
obs = stats(ya, z, x, ate)
end
import delimited using "$sim/ch09_fig91_draws.csv", clear
mata:
V = st_data(., .)
S = J(rows(V), 3, .)
for (j = 1; j <= rows(V); j++) S[j, .] = stats(ya, V[j, .]', x, ate)
tol = 1e-12 :* colmax((J(1, 3, 1) \ abs(obs)))
st_numscalar("pf", mean(S[., 1] :>= obs[1] - tol[1]))
st_numscalar("pd", mean(abs(S[., 2]) :>= abs(obs[2]) - tol[2]))
st_numscalar("pv", mean(abs(S[., 3]) :>= abs(obs[3]) - tol[3]))
end
psc ex9_1_ri_f pf
psc ex9_1_ri_diff pd
psc ex9_1_ri_dvar pv

* Rosen: Tables 9.4 and 9.5 (the authors' do-file)
use "$data/GerberGreebBook_Chapter9_Rosen.dta", clear
gen long id = _n
local list ""
foreach h in 0 1 {
    quietly tab Response Colin_Jose if Hispanic == `h', chi2
    local list "`list' h`h' `r(chi2)'"
}
foreach j in 0 1 {
    quietly tab Response Good_Bad_Grammar if Colin_Jose == `j', chi2
    local list "`list' j`j' `r(chi2)'"
}
pnum ex9_19_tab94 `list'
local list ""
foreach h in 0 1 {
    foreach j in 0 1 {
        quietly tab Response Good_Bad_Grammar if Hispanic == `h' & Colin_Jose == `j', chi2
        local list "`list' h`h'j`j' `r(chi2)'"
    }
}
pnum ex9_19_tab95 `list'
* regressions for chapter
gen HispXJose= Hispanic* Colin_Jose
gen HispXBadGrammar= Hispanic*Good_Bad_Grammar
gen JoseXBadGrammar=Colin_Jose*Good_Bad_Grammar
gen HispXJoseXBadGrammar=Hispanic*Colin_Jose*Good_Bad_Grammar
* one interaction
reg   Response   Colin_Jose    Hispanic HispXJose
pex ex9_19_reg1
* all 2-way interactions
reg   Response   Colin_Jose    Good_Bad_Grammar Hispanic HispXJose HispXBadGrammar JoseXBadGrammar
pex ex9_19_reg2
* fully saturated model
reg   Response   Colin_Jose    Good_Bad_Grammar Hispanic HispXJose HispXBadGrammar JoseXBadGrammar HispXJoseXBadGrammar
pex ex9_19_reg3

* Rosen.R: nested F tests and their randomization p-values
reg Response Colin_Jose Good_Bad_Grammar JoseXBadGrammar
test JoseXBadGrammar
psc ex9_19_rosen_f1 r(F)
reg Response Colin_Jose Good_Bad_Grammar JoseXBadGrammar Hispanic HispXJose HispXBadGrammar HispXJoseXBadGrammar
test HispXJose HispXBadGrammar HispXJoseXBadGrammar
psc ex9_19_rosen_f2 r(F)
reg Response Colin_Jose Good_Bad_Grammar
local a1 = _b[Colin_Jose]
local b1 = _b[Good_Bad_Grammar]
reg Response Colin_Jose Good_Bad_Grammar JoseXBadGrammar Hispanic
local a2 = _b[Colin_Jose]
local b2 = _b[Good_Bad_Grammar]
local c2 = _b[JoseXBadGrammar]
mata:
Yr = st_data(., "Response"); Jo = st_data(., "Colin_Jose"); Go = st_data(., "Good_Bad_Grammar"); H = st_data(., "Hispanic")
a1 = strtoreal(st_local("a1")); b1 = strtoreal(st_local("b1"))
a2 = strtoreal(st_local("a2")); b2 = strtoreal(st_local("b2")); c2 = strtoreal(st_local("c2"))
y001 = Yr - a1 * Jo - b1 * Go
y002 = Yr - a2 * Jo - b2 * Go - c2 * Jo :* Go
one = J(rows(Yr), 1, 1)
real scalar nf(real colvector y, real matrix Xs, real matrix Xl) {
    real scalar s1, s2
    s1 = ssr(y, Xs); s2 = ssr(y, Xl)
    return(((s1 - s2) / (cols(Xl) - cols(Xs))) / (s2 / (rows(y) - cols(Xl))))
}
real rowvector rosenF(real colvector t) {
    external real colvector y001, y002, one, H
    external real scalar a1, b1, a2, b2, c2
    real colvector j, g, y1, y2
    j = t :> 1; g = mod(t, 10)
    y1 = y001 + a1 * j + b1 * g
    y2 = y002 + a2 * j + b2 * g + c2 * j :* g
    return((nf(y1, (one, j, g), (one, j, g, j :* g)), nf(y2, (one, j, g, j :* g, H), (one, j, g, j :* g, H, j :* H, g :* H, j :* g :* H))))
}
obs = rosenF(10 * Jo + Go)
end
import delimited using "$sim/ch09_rosen_draws.csv", clear
mata:
V = st_data(., .)
S = J(rows(V), 2, .)
for (r = 1; r <= rows(V); r++) S[r, .] = rosenF(V[r, .]')
st_numscalar("p1", mean(S[., 1] :>= obs[1] - 1e-12 * max((1, obs[1]))))
st_numscalar("p2", mean(S[., 2] :>= obs[2] - 1e-12 * max((1, obs[2]))))
end
psc ex9_19_rosen_ri1 p1
psc ex9_19_rosen_ri2 p2

parity_close
