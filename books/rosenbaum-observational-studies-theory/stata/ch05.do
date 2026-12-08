* Rosenbaum, An Introduction to the Theory of Observational Studies (2025),
* Chapter 5: the distance matrices of two-criteria matching (ch05.do), the
* formulas of iTOS's addMahal, addNearExact, addcaliper, addinteger and
* addquantile in Mata.
clear all
do itos_setup.do
parity_open ch05

* pmat <id> <prefix> <matrix>: cells as <prefix><i>_<j>
capture program drop pmat
program define pmat
    args id prefix mat
    forvalues i = 1/`=rowsof(`mat')' {
        forvalues j = 1/`=colsof(`mat')' {
            file write pfile "`id',`prefix'`i'_`j'," %21.0g (`mat'[`i',`j']) ",0" _n
        }
    }
end

mata:
// addMahal: rank-based Mahalanobis distance (ranks rescaled to the
// variance of untied ranks), generalized inverse
real matrix rkmahal(real matrix x, real colvector t)
{
    real scalar n, k, i, j
    real matrix r, cv, ic, rt, rc, out
    real rowvector d
    real colvector rat
    n = rows(x); k = cols(x)
    r = J(n, k, .)
    for (j = 1; j <= k; j++) r[., j] = itos_rank(x[., j])
    cv = variance(r)
    rat = sqrt((n * (n + 1) / 12) :/ diagonal(cv))
    cv = diag(rat) * cv * diag(rat)
    ic = pinv(cv)
    rt = select(r, t); rc = select(r, !t)
    out = J(rows(rt), rows(rc), .)
    for (i = 1; i <= rows(rt); i++) for (j = 1; j <= rows(rc); j++) {
        d = rt[i, .] - rc[j, .]
        out[i, j] = d * ic * d'
    }
    return(out)
}
// treated values down the rows, control values across the columns
real matrix rowsT(real colvector x, real colvector t) return(J(1, sum(!t), select(x, t)))
real matrix colsC(real colvector x, real colvector t) return(J(sum(t), 1, select(x, !t)'))
real matrix nearexact(real colvector x, real colvector t, real scalar pen)
{
    return((rowsT(x, t) :!= colsC(x, t)) * pen)
}
real matrix caliper(real colvector x, real colvector t, real scalar lo, real scalar hi, real scalar pen, real scalar two)
{
    real matrix dif, o
    dif = rowsT(x, t) - colsC(x, t)
    o = ((dif :> hi) + (dif :< lo)) * pen
    if (two) o = o + ((dif :> 2 * hi) + (dif :< 2 * lo)) * pen
    return(o)
}
real matrix intpen(real colvector x, real colvector t, real scalar pen)
{
    return(abs(rowsT(x, t) - colsC(x, t)) * pen)
}
// R's quantile(), type 7
real scalar q7(real colvector x, real scalar p)
{
    real colvector s
    real scalar h, lo
    s = sort(x, 1)
    h = (rows(s) - 1) * p + 1; lo = floor(h)
    return(lo >= rows(s) ? s[rows(s)] : s[lo] + (h - lo) * (s[lo + 1] - s[lo]))
}
end

import delimited using "$csv/binge.csv", clear asdouble case(preserve)
preserve
keep if inlist(SEQN, 109315, 109365, 109266, 109273, 109290)
mata:
t = st_sdata(., "AlcGroup") :== "B"
age = st_data(., "age"); fem = st_data(., "female")
st_matrix("M", rkmahal((age, fem), t))
st_matrix("F", nearexact(fem, t, 1000))
st_matrix("A40", nearexact(age :< 40, t, 10))
st_matrix("ALL", nearexact(fem, t, 1000) + nearexact(age :< 40, t, 10) + nearexact(age :< 60, t, 5))
st_matrix("C1", caliper(age, t, -10, 10, 1000, 0))
st_matrix("C2", caliper(age, t, -10, 10, 1000, 1))
st_matrix("C3", caliper(age, t, -10, 10, 1000, 1))
st_matrix("C4", caliper(age, t, -2, 10, 1000, 1))
end
pmat ex5_4_mahal d M
pmat ex5_4_nearexact f F
pmat ex5_4_nearexact a40_ A40
pmat ex5_4_nearexact all ALL
forvalues k = 1/4 {
    pmat ex5_4_caliper c`k'_ C`k'
}
restore, preserve
keep if inlist(SEQN, 109315, 109365, 109266, 109273, 109290, 109332)
mata: st_matrix("E", intpen(st_data(., "education"), st_sdata(., "AlcGroup") :== "B", 3))
pmat ex5_4_integer e E
restore

* addquantile on age, B against P, cut at the quartiles; first 5 x 7 cells
keep if AlcGroup != "N"
mata:
t = st_sdata(., "AlcGroup") :== "B"
age = st_data(., "age")
q = (q7(age, .25), q7(age, .5), q7(age, .75))
lev = 1 :+ rowsum(J(1, 3, age) :> J(rows(age), 1, q))
st_matrix("Q", intpen(lev, t, 5)[1..5, 1..7])
end
pmat ex5_4_quantile q Q

parity_close
