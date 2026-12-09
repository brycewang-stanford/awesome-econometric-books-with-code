* Rosenbaum, An Introduction to the Theory of Observational Studies (2025),
* Chapter 12: mercury, an unaffected outcome (ch12.do).
clear all
do itos_setup.do
parity_open ch12

import delimited using "$csv/aHDL.csv", clear asdouble case(preserve)
foreach g in Daily Never PastBinge Rarely {
    quietly count if missing(mmercury) & grp == "`g'"
    pnum ex12_1_mercury miss_`g' r(N)
    quietly count if !missing(mmercury) & grp == "`g'"
    pnum ex12_1_mercury obs_`g' r(N)
}

* Huber M-estimates of location by group (aHDLt), MASS::huber(y, k = 1.5,
* tol = 1e-6): start at the median, scale s = 1.4826 * MAD fixed, iterate
* mu1 = mean(min(max(mu - k s, y), mu + k s)) until |mu - mu1| < tol * s,
* returning the iterate before the one that met the tolerance (as R does).
mata:
real scalar itos_med(real colvector y)
{
    real colvector x
    real scalar n
    x = sort(y, 1); n = rows(x)
    return(mod(n, 2) ? x[(n + 1) / 2] : (x[n / 2] + x[n / 2 + 1]) / 2)
}
void itos_huber(string scalar v, string scalar touse, real scalar k, real scalar tol)
{
    real colvector y, yy
    real scalar mu, s, mu1
    y = st_data(., v, touse)
    mu = itos_med(y)
    s = 1.4826 * itos_med(abs(y :- mu))
    while (1) {
        yy = rowmin((rowmax((J(rows(y), 1, mu - k * s), y)), J(rows(y), 1, mu + k * s)))
        mu1 = sum(yy) / rows(y)
        if (abs(mu - mu1) < tol * s) break
        mu = mu1
    }
    st_numscalar("r(mu)", mu); st_numscalar("r(s)", s)
}
end
import delimited using "$csv/aHDLt.csv", clear asdouble case(preserve)
foreach v in hdl bmi {
    foreach g in B D N R {
        capture drop touse
        generate byte touse = grpL == "`g'" & !missing(`v')
        mata: itos_huber("`v'", "touse", 1.5, 1e-6)
        pnum ex12_2_huber `v'_`g'_mu r(mu) `v'_`g'_s r(s)
    }
}

parity_close
