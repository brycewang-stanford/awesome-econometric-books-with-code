* tsml.do -- Mata log likelihoods for the models Stata 18 has no command for
* (book-local parity helper, run with `do tsml.do` after ts_setup.do).
*
*   ACD(r,s) with exponential or Weibull innovations, as Tsay's acd.r:
*     psi_t = omega + sum alpha_i x_{t-i} + sum beta_j psi_{t-j}, t > max(r,s),
*     psi before that = mean(x); the log likelihood sums over t > max(r,s).
*   NGARCH(1,1) (Engle-Ng, rugarch NAGARCH) and APARCH(1,1) (rugarch apARCH),
*     normal errors, rugarch's start: the first sigma^delta = mean(|e|^delta).
*   GARCH(1,1) with the Fernandez-Steel skewed t of fGarch (sstd), Stata's
*     start (pre-sample e^2 and sigma^2 equal to mean(e^2)), optional AR(1)
*     disturbance without a mean (pre-sample disturbance zero).
*
* tsml_repost: the parameters of an mlexp fit as one equation.
*
* tsml_fit <model> <y> <start> <names>: maximise with Mata's optimize()
* (BFGS, then Newton-Raphson with numerical derivatives and tight
* tolerances), then take the last Newton steps and the observed information
* with tsml_deriv(), post b and the OIM covariance with ereturn post, so that
* pex exports them; e(ll) is the maximised log likelihood.
* tsml_deriv: gradient and Hessian by central differences along the columns of
* the Cholesky factor of the covariance matrix, with steps of .01 and .005
* standard errors, extrapolated to zero (Richardson); the likelihood is summed in
* quad precision, or its rounding error shows in them. optimize() alone uses
* other steps along the axes, and its standard errors are only good to 1e-3.
* The skewed t density has a jump of its second derivative at z = 0, and in
* the AR(1) example one shock is 6e-5 from it: the differences then hold every
* shock on the side of z = 0 where it is at the estimates (tsml_side).

version 18
capture mata: mata drop tsml_*()
mata:
real scalar tsml_acd(real rowvector b, real colvector x, real scalar r, real scalar s, real scalar weib)
{
    real scalar T, ist, m, t, i, j, p, k, c1, e
    real colvector psi, ll
    T = rows(x); ist = max((r, s)) + 1; m = mean(x)
    if (weib) {
        k = b[2 + r + s]
        if (k <= 0) return(.)
        c1 = gamma(1 + 1/k)
    }
    psi = J(T, 1, m); ll = J(T, 1, 0)
    for (t = ist; t <= T; t++) {
        p = b[1]
        for (i = 1; i <= r; i++) p = p + b[1 + i]*x[t - i]
        for (j = 1; j <= s; j++) p = p + b[1 + r + j]*psi[t - j]
        if (p <= 0) return(.)
        psi[t] = p
        e = x[t]/p
        if (weib) ll[t] = ln(k) + k*ln(c1) + (k - 1)*ln(e) - ln(p) - (c1*e)^k
        else      ll[t] = -ln(p) - e
    }
    return(quadsum(ll))
}

real scalar tsml_ldsstd(real scalar x, real scalar nu, real scalar xi, real scalar t)
{
    external real colvector tsml_side
    external real scalar tsml_mode    // 0 free, 1 store the sides, 2 hold them
    real scalar m1, mu, sig, z, Xi, g, c
    m1 = 2*sqrt(nu - 2)/(nu - 1)*exp(lngamma(0.5 + nu/2) - lngamma(0.5) - lngamma(nu/2))
    mu = m1*(xi - 1/xi)
    sig = sqrt((1 - m1^2)*(xi^2 + 1/xi^2) + 2*m1^2 - 1)
    z = x*sig + mu
    if (tsml_mode == 1) tsml_side[t] = (z >= 0)
    Xi = (z >= 0 ? xi : 1/xi)
    if (tsml_mode == 2) Xi = (tsml_side[t] ? xi : 1/xi)
    g = 2/(xi + 1/xi)
    c = sqrt(nu/(nu - 2))
    return(ln(g) + ln(tden(nu, z/Xi*c)) + ln(c) + ln(sig))
}

real scalar tsml_garch(real rowvector b, real colvector y, string scalar model)
{
    real scalar T, t, mu, om, al, be, th, ga, de, nu, xi, phi, m
    real colvector e, h, ll
    T = rows(y)
    if (model == "ngarch") {
        mu = b[1]; om = b[2]; al = b[3]; be = b[4]; th = b[5]
        e = y :- mu; h = J(T, 1, .); h[1] = mean(e:^2)
        for (t = 2; t <= T; t++) h[t] = om + al*(e[t-1] - th*sqrt(h[t-1]))^2 + be*h[t-1]
    }
    else if (model == "aparch" | model == "aparch2") {
        mu = b[1]; om = b[2]; al = b[3]; ga = b[4]; be = b[5]
        de = (model == "aparch" ? b[6] : 2)
        if (de <= 0 | abs(ga) >= 1) return(.)
        e = y :- mu; h = J(T, 1, .); h[1] = mean(abs(e):^de)
        for (t = 2; t <= T; t++) h[t] = om + al*(abs(e[t-1]) - ga*e[t-1])^de + be*h[t-1]
        if (min(h) <= 0) return(.)
        h = h:^(2/de)
    }
    else {
        if (model == "sstd") {
            mu = b[1]; om = b[2]; al = b[3]; be = b[4]; nu = b[5]; xi = b[6]
            e = y :- mu
        }
        else {
            phi = b[1]; om = b[2]; al = b[3]; be = b[4]; nu = b[5]; xi = b[6]
            e = y; e[|2 \ T|] = y[|2 \ T|] - phi*y[|1 \ T-1|]
        }
        if (nu <= 2 | xi <= 0) return(.)
        m = mean(e:^2); h = J(T, 1, .); h[1] = om + (al + be)*m
        for (t = 2; t <= T; t++) h[t] = om + al*e[t-1]^2 + be*h[t-1]
        if (min(h) <= 0) return(.)
        ll = J(T, 1, 0)
        for (t = 1; t <= T; t++) ll[t] = tsml_ldsstd(e[t]/sqrt(h[t]), nu, xi, t) - 0.5*ln(h[t])
        return(quadsum(ll))
    }
    if (min(h) <= 0) return(.)
    return(quadsum(-0.5*ln(2*pi()) :- 0.5*ln(h) :- 0.5*(e:^2):/h))
}

void tsml_eval(real scalar todo, real rowvector b, real colvector y, string scalar model,
               real scalar v, g, H)
{
    if (model == "acd_exp")        v = tsml_acd(b, y, 1, 1, 0)
    else if (model == "acd_wei")   v = tsml_acd(b, y, 1, 1, 1)
    else if (model == "acd12_wei") v = tsml_acd(b, y, 1, 2, 1)
    else                           v = tsml_garch(b, y, model)
}

real scalar tsml_f(real rowvector b, real colvector y, string scalar model)
{
    real scalar v
    v = .
    tsml_eval(0, b, y, model, v, ., .)
    return(v)
}

/* gradient and Hessian of f(b + z*D') at z = 0 by central differences of step h */
void tsml_diff(real rowvector b, real matrix D, real scalar h, real colvector y,
               string scalar model, real rowvector g, real matrix H)
{
    real scalar k, i, j, f0
    real rowvector fp, fm, di, dj
    k = cols(b); f0 = tsml_f(b, y, model)
    fp = J(1, k, .); fm = J(1, k, .); H = J(k, k, .)
    for (i = 1; i <= k; i++) {
        di = h*D[., i]'
        fp[i] = tsml_f(b + di, y, model); fm[i] = tsml_f(b - di, y, model)
        H[i, i] = (fp[i] - 2*f0 + fm[i])/h^2
        for (j = 1; j < i; j++) {
            dj = h*D[., j]'
            H[i, j] = (tsml_f(b + di + dj, y, model) - tsml_f(b + di - dj, y, model) -
                       tsml_f(b - di + dj, y, model) + tsml_f(b - di - dj, y, model))/(4*h^2)
            H[j, i] = H[i, j]
        }
    }
    g = (fp - fm)/(2*h)
}

/* Newton step and covariance matrix at b, from directions D with D*D' close to V */
void tsml_deriv(real rowvector b, real matrix D, real colvector y, string scalar model,
                real rowvector step, real matrix V)
{
    real rowvector g, g2
    real matrix H, H2
    external real colvector tsml_side
    external real scalar tsml_mode
    tsml_side = J(rows(y), 1, .)
    tsml_mode = 1
    (void) tsml_f(b, y, model)
    tsml_mode = 2
    tsml_diff(b, D, .01, y, model, g=., H=.)
    tsml_diff(b, D, .005, y, model, g2=., H2=.)
    g = (4*g2 - g)/3
    H = (4*H2 - H)/3
    tsml_mode = 0
    V = D*invsym(-H)*D'
    step = g*invsym(-H)*D'
}

void tsml_run(string scalar model, string scalar yvar, string scalar touse, real rowvector b0)
{
    transmorphic S
    real colvector y
    real rowvector b, step
    real matrix V
    real scalar i
    external real scalar tsml_mode
    tsml_mode = 0
    y = st_data(., yvar, touse)
    S = optimize_init()
    optimize_init_evaluator(S, &tsml_eval())
    optimize_init_evaluatortype(S, "d0")
    optimize_init_argument(S, 1, y)
    optimize_init_argument(S, 2, model)
    optimize_init_params(S, b0)
    optimize_init_technique(S, "bfgs 50 nr 200")
    optimize_init_conv_maxiter(S, 1000)
    optimize_init_conv_ptol(S, 1e-12)
    optimize_init_conv_vtol(S, 1e-14)
    optimize_init_conv_nrtol(S, 1e-7)
    optimize_init_tracelevel(S, "value")
    b = optimize(S)
    V = optimize_result_V_oim(S)
    for (i = 1; i <= 3; i++) {
        tsml_deriv(b, cholesky(V), y, model, step=., V)
        b = b + step
    }
    tsml_deriv(b, cholesky(V), y, model, step=., V)
    st_matrix("tsml_b", b)
    st_matrix("tsml_V", V)
    st_numscalar("tsml_ll", tsml_f(b, y, model))
    st_numscalar("tsml_N", rows(y))
    st_numscalar("tsml_conv", optimize_result_converged(S))
}
end

capture program drop tsml_fit
program define tsml_fit, eclass
    * tsml_fit <model> <y> "<start values>" "<names>" [if]
    gettoken model 0 : 0
    gettoken y 0 : 0
    gettoken start 0 : 0
    gettoken names 0 : 0
    syntax [if]
    marksample touse, novarlist
    markout `touse' `y'
    mata: tsml_run("`model'", "`y'", "`touse'", strtoreal(tokens("`start'")))
    matrix colnames tsml_b = `names'
    matrix colnames tsml_V = `names'
    matrix rownames tsml_V = `names'
    local N = tsml_N
    ereturn post tsml_b tsml_V, obs(`N')
    ereturn scalar ll = tsml_ll
    ereturn scalar converged = tsml_conv
    di as txt "`model': log likelihood " %20.0g e(ll) ", converged " e(converged)
    ereturn display
end

capture program drop tsml_repost
program define tsml_repost, eclass
    * tsml_repost: re-post e(b) and e(V) of an mlexp fit ({xi}, {sigma}, ...:
    * one equation per parameter) as one equation named by the parameters,
    * so that pex exports every parameter
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    if "`: word 1 of `names''" == "_cons" local names : coleq `b'
    local N = e(N)
    local ll = e(ll)
    matrix colnames `b' = `names'
    matrix colnames `V' = `names'
    matrix rownames `V' = `names'
    matrix coleq `b' = _
    matrix coleq `V' = _
    matrix roweq `V' = _
    ereturn post `b' `V', obs(`N')
    ereturn scalar ll = `ll'
end
