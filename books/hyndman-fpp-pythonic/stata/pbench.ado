*! pbench -- benchmark forecasts of FPP Section 5.2/5.5 (mean, naive,
*! seasonal naive, drift) with normal 80% and 95% intervals, written to the
*! parity file as f1..fh, l80_1.., u80_1.., l95_1.., u95_1...
*! Residual standard deviations follow FPP Table 5.2: sigma^2 = sum e^2 /
*! (T - K - M) with K parameters and M missing residuals.
*! lambda(#) forecasts the Box-Cox transformed series and back-transforms;
*! biasadj replaces the point forecast by the bias-adjusted mean.
*! The forecasts are also left in matrix r(F) (columns f se lo80 hi80 lo95 hi95).
program define pbench, rclass
    version 18
    syntax anything(name=id) , Var(varname) Method(string) H(integer) ///
        [Period(integer 1) LAMbda(string) BIASadj NOEXport]
    tempname F
    mata: _pbench("`var'", "`method'", `h', `period', "`lambda'", "`biasadj'" != "", "`F'")
    if "`noexport'" == "" {
        local names f se l80_ u80_ l95_ u95_
        foreach c in 1 3 4 5 6 {
            local nm : word `c' of `names'
            forvalues j = 1/`h' {
                pnum `id' `nm'`j' `F'[`j',`c']
            }
        }
    }
    return matrix F = `F'
end

mata:
void _pbench(string scalar v, string scalar m, real scalar h, real scalar p,
             string scalar lam, real scalar adj, string scalar out)
{
    real colvector y, e, f, se, j, back
    real scalar T, s2, b, L
    y = st_data(., v)
    y = select(y, y :< .)
    L = (lam == "" ? . : strtoreal(lam))
    if (L < .) y = (L == 0 ? ln(y) : (y:^L :- 1) :/ L)
    T = rows(y)
    j = (1::h)
    if (m == "mean") {
        f = J(h, 1, mean(y))
        s2 = variance(y)
        se = J(h, 1, sqrt(s2 * (1 + 1/T)))
    }
    else if (m == "naive") {
        e = y[|2 \ T|] - y[|1 \ T-1|]
        s2 = sum(e:^2) / (T - 1)
        f = J(h, 1, y[T])
        se = sqrt(s2 :* j)
    }
    else if (m == "snaive") {
        e = y[|p+1 \ T|] - y[|1 \ T-p|]
        s2 = sum(e:^2) / (T - p)
        f = y[T - p :+ 1 :+ mod(j :- 1, p)]
        se = sqrt(s2 :* (floor((j :- 1) :/ p) :+ 1))
    }
    else if (m == "drift") {
        b = (y[T] - y[1]) / (T - 1)
        e = y[|2 \ T|] - y[|1 \ T-1|] :- b
        s2 = sum(e:^2) / (T - 2)
        f = y[T] :+ b :* j
        se = sqrt(s2 :* j :* (1 :+ j :/ (T - 1)))
    }
    else _error("unknown method " + m)
    real matrix F
    F = (f, se, f - invnormal(.9) * se, f + invnormal(.9) * se,
         f - invnormal(.975) * se, f + invnormal(.975) * se)
    if (L < .) {
        for (k = 1; k <= 6; k++) {
            if (k == 2) continue
            F[., k] = (L == 0 ? exp(F[., k]) : (L :* F[., k] :+ 1):^(1/L))
        }
        if (adj) {
            back = F[., 1]
            if (L == 0) F[., 1] = back :* (1 :+ se:^2 :/ 2)
            else F[., 1] = back :* (1 :+ se:^2 :* (1 - L) :/ (2 :* (L :* f :+ 1):^2))
        }
    }
    st_matrix(out, F)
}
end
