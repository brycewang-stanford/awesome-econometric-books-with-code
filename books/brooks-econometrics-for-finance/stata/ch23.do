* Brooks, Chapter 23 -- simulation methods (ch23.do)
* The draws are NumPy's, written by ch23_simulation.py (run it first).
clear all
do bf_setup.do
parity_open ch23
global tight technique(nr) nrtolerance(1e-9) tolerance(1e-10) ltolerance(1e-12) iterate(300)

capture program drop pquant
program define pquant
    * NumPy's default percentile: linear interpolation between order statistics
    args id v
    sort `v'
    foreach q in 1 5 10 {
        local h = (_N - 1) * `q' / 100
        local lo = floor(`h') + 1
        local fr = `h' - floor(`h')
        pnum `id' q`q' `v'[`lo']+`fr'*(`v'[`lo'+1]-`v'[`lo'])
    }
end

* 23.1 Dickey-Fuller critical values: 2,000 random walks of 1,000 observations
use "$bf/sim/df_draws.dta", clear
local T = 1000
gen long rep = ceil(_n/`T')
gen int t = mod(_n-1, `T') + 1
bysort rep (t): gen double y = sum(cond(_n == 1, 0, e))
by rep: gen double dy = y - y[_n-1]
by rep: gen double ly = y[_n-1]
gen double tr = t - 1
local R = _N / `T'
tempname post
tempfile tstats
postfile `post' double(t1 t2 t3) using `tstats'
forvalues r = 1/`R' {
    local a = (`r'-1)*`T' + 2
    local b = `r'*`T'
    quietly regress dy ly in `a'/`b', noconstant
    local t1 = _b[ly]/_se[ly]
    quietly regress dy ly in `a'/`b'
    local t2 = _b[ly]/_se[ly]
    quietly regress dy ly tr in `a'/`b'
    post `post' (`t1') (`t2') (_b[ly]/_se[ly])
}
postclose `post'
use `tstats', clear
pquant sec23_1_df_none t1
pquant sec23_1_df_const t2
pquant sec23_1_df_trend t3

* 23.2 Asian option
use "$bf/sim/asian_draws.dta", clear
local S0 = 6289.70
local K = 6500
local Tm = 0.5
local r = 0.0624
local d = 0.0242
local s = 0.2652
local n = 125
local dt = `Tm'/`n'
gen long sim = ceil(_n/`n')
bysort sim: gen double lnS = ln(`S0') + sum((`r'-`d'-0.5*`s'^2)*`dt' + `s'*sqrt(`dt')*z)
gen double S = exp(lnS)
collapse (mean) avg = S, by(sim)
gen double call = max(avg - `K', 0)*exp(-`r'*`Tm')
gen double put = max(`K' - avg, 0)*exp(-`r'*`Tm')
quietly summarize call
local c = r(mean)
quietly summarize put
pnum sec23_2_asian call `c' put r(mean)

* 23.3 MCRR by bootstrapping GARCH residuals
use "$bf/sim/mcrr_idx.dta", clear
mata: I = st_data(., "i1 i2 i3 i4 i5 i6 i7 i8 i9 i10") :+ 1
use "$bf/sp500.dta", clear
gen t = _n
tsset t
gen double ret = 100*ln(sp500/L.sp500)
local P = sp500[_N]
arch ret, arch(1) garch(1) $tight vce(opg)
file write pfile "sec23_3_garch,m," %21.0g (_b[ret:_cons]) "," %21.0g (_se[ret:_cons]) _n
file write pfile "sec23_3_garch,a1," %21.0g (_b[ARCH:L.arch]) "," %21.0g (_se[ARCH:L.arch]) _n
file write pfile "sec23_3_garch,b1," %21.0g (_b[ARCH:L.garch]) "," %21.0g (_se[ARCH:L.garch]) _n
file write pfile "sec23_3_garch,w," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
file write pfile "sec23_3_garch,_N," %21.0g (e(N)) "," _n
local mu = _b[ret:_cons]/100
predict double u if e(sample), residuals
predict double v if e(sample), variance
gen double sres = u/sqrt(v)
local N = _N
tsappend, add(10)
predict double vf, variance dynamic(`N'+1)
mata {
    S = st_data(., "sres", 0)
    vf = st_data(., "vf")
    h = vf[(rows(vf)-9)::rows(vf)]' :/ 100^2
    rtf = J(rows(I), 10, .)
    for (j = 1; j <= 10; j++) rtf[., j] = `mu' :+ sqrt(h[j]) :* S[I[., j]]
    lp = rtf
    for (j = 2; j <= 10; j++) lp[., j] = lp[., j-1] + rtf[., j]
    mn = rowmin(lp)
    mx = rowmax(lp)
    sdl = sqrt(mean((mn :- mean(mn)):^2))
    sds = sqrt(mean((mx :- mean(mx)):^2))
    st_numscalar("h1", h[1])
    st_numscalar("h10", h[10])
    st_numscalar("mcrrl", 1 - exp(-1.645*sdl + mean(mn)))
    st_numscalar("mcrrs", exp(1.645*sds + mean(mx)) - 1)
}
pnum sec23_3_mcrr h1 scalar(h1) h10 scalar(h10) long scalar(mcrrl) short scalar(mcrrs)
parity_close
