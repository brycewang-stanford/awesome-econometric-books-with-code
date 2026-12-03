* Common set-up of the reference runs: the parity helpers, the data cache
* (python dn_data.py writes every data set there as .dta), dn_draws() to read
* the random draws a chapter script saved with save_draws(), and dn_hc() for
* EHW standard errors of many small regressions in Mata.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env DING_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/ding-data"
global dd "`cache'"
mata:
// r x c doubles, row-major, after skipping `skip' doubles of the file
real matrix dn_draws(string scalar name, real scalar r, real scalar c, | real scalar skip)
{
    real scalar fh, C
    real matrix X
    fh = fopen(st_global("dd") + "/sim/" + name + ".bin", "r")
    C = bufio()
    bufbyteorder(C, 2)
    if (args() == 4) {
        if (skip > 0) fseek(fh, 8 * skip, -1)
    }
    X = fbufget(C, fh, "%8z", r, c)
    fclose(fh)
    return(X)
}
// OLS of y on X (X includes the constant): b, and the HC variance of type
// "ols", "hc0", "hc1", "hc2" or "hc3" in V
void dn_ols(real colvector y, real matrix X, string scalar type,
            real colvector b, real matrix V)
{
    real matrix XXi
    real colvector e, h, w
    real scalar n, k
    n = rows(X); k = cols(X)
    XXi = invsym(cross(X, X))
    b = XXi * cross(X, y)
    e = y - X * b
    if (type == "ols") {
        V = XXi * (cross(e, e) / (n - k))
        return
    }
    h = rowsum((X * XXi) :* X)
    if (type == "hc0") w = e:^2
    else if (type == "hc1") w = e:^2 * n / (n - k)
    else if (type == "hc2") w = e:^2 :/ (1 :- h)
    else w = e:^2 :/ (1 :- h):^2
    V = XXi * cross(X, w, X) * XXi
}
// fitted probabilities of a logit of z on X (X holds the constant), Newton's method
real colvector dn_logit(real colvector z, real matrix X)
{
    real colvector b, p, step
    real scalar it
    b = J(cols(X), 1, 0)
    for (it = 1; it <= 100; it++) {
        p = invlogit(X * b)
        step = invsym(cross(X, p :* (1 :- p), X)) * cross(X, z - p)
        b = b + step
        if (max(abs(step)) < 1e-12) break
    }
    return(invlogit(X * b))
}
// fitted values for all rows of an OLS of y on X fitted where w == 1
real colvector dn_olsfit(real colvector y, real matrix X, real colvector w)
{
    return(X * (invsym(cross(X, w, X)) * cross(X, w, y)))
}
// R's scale(): centre and divide by the sd (n - 1)
real matrix dn_scale(real matrix X)
{
    real rowvector m, s
    m = mean(X)
    s = sqrt(diagonal(variance(X)))'
    return((X :- m) :/ s)
}
end
