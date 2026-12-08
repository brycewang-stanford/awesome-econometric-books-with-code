* Enders, Applied Econometric Time Series (4th ed.), Chapter 7 (ch07.do).
clear all
do aets_setup.do
do aets_progs.do
parity_open ch07

capture program drop pthresh
program define pthresh
    * pthresh <id> <y> <threshold var> <trim> <regressors...> [if]: threshold model with every
    * coefficient switching when th > c; c over the sorted values from position floor(trim*n)+1
    * to n-floor(trim*n) of the estimation sample; exports the SSR-minimising c and its SSR
    syntax anything [if]
    gettoken id anything : anything
    gettoken y anything : anything
    gettoken th anything : anything
    gettoken trim X : anything
    marksample touse, novarlist
    tempvar ok hi lo
    quietly regress `y' `X' if `touse'
    quietly gen byte `ok' = e(sample)
    quietly replace `ok' = 0 if missing(`th')
    quietly count if `ok'
    local n = r(N)
    local nlo = floor(`trim'*`n')
    preserve
    quietly keep if `ok'
    sort `th'
    tempname C
    mkmat `th', matrix(`C')
    restore
    local best .
    local bestc .
    quietly gen double `hi' = .
    quietly gen double `lo' = .
    local xs
    foreach x of local X {
        tempvar h`x' l`x'
        quietly gen double `h`x'' = .
        quietly gen double `l`x'' = .
        local xs `xs' `h`x'' `l`x''
    }
    forvalues i = `=`nlo'+1'/`=`n'-`nlo'' {
        * compare with the matrix element itself: a macro would round the threshold
        quietly replace `hi' = (`th' > `C'[`i',1]) if `ok'
        quietly replace `lo' = 1 - `hi' if `ok'
        quietly summarize `hi' if `ok'
        if r(mean) == 0 | r(mean) == 1 continue
        foreach x of local X {
            quietly replace `h`x'' = `x'*`hi' if `ok'
            quietly replace `l`x'' = `x'*`lo' if `ok'
        }
        quietly regress `y' `hi' `lo' `xs' if `ok', noconstant
        if e(rss) < `best' {
            local best = e(rss)
            scalar pthresh_c = `C'[`i',1]
        }
    }
    pnum `id' threshold scalar(pthresh_c) ssr `best'
end

* pages 432-434: y_break
import delimited using "$csv/y_break.csv", clear asdouble
gen t = _n
tsset t
gen double y = y_break
gen double dummy = t >= 101
gen double d2 = dummy*L.y
regress y L.y
pex sec7_432_ar1
regress y L.y dummy
pex sec7_432_dummy
regress y L.y d2
pex sec7_432_d2
regress y L.y dummy d2
pex sec7_432_both
test dummy d2
ptest sec7_432_both_f
local best .
forvalues i = 15/135 {
    quietly replace dummy = t > `i'
    quietly replace d2 = dummy*L.y
    quietly regress y L.y dummy d2
    if e(rss) < `best' {
        local best = e(rss)
        local bi = `i'
    }
}
pnum sec7_432_grid break_after `bi' ssr `best'
regress y L.y
estat sbsingle
psc sec7_432_supw r(chi2_swald)

* pages 433-436: unemployment
import delimited using "$csv/unrate.csv", clear asdouble
gen t = _n
tsset t
gen double dur = D.unrate
regress dur L(1/4).dur L12.dur
pex sec7_433_ar
estat ovtest
psc sec7_433_reset r(F)
predict double fitted if e(sample), xb
predict double resid if e(sample), residuals
plb sec7_433_q resid 5 4 8 12
gen double f2 = fitted^2
gen double f3 = fitted^3
gen double f4 = fitted^4
regress resid L(1/4).dur L12.dur f2 f3 f4
pex sec7_433_reset_aux
test f2 f3 f4
ptest sec7_433_reset_aux_f
gen double res2 = resid^2
plb sec7_433_mcleodli res2 0 2
regress res2 L(1/2).res2
pex sec7_433_arch
test L.res2 L2.res2
ptest sec7_433_arch_f
regress resid L.res2
pex sec7_433_res_on_res2
gen double dur_l1 = L.dur
gen double dur_l2 = L2.dur
gen double dur_l3 = L3.dur
gen double dur_l4 = L4.dur
gen double dur_l12 = L12.dur
foreach d in 1 2 3 {
    pthresh sec7_433_thresh`d' dur dur_l`d' 0.10 dur_l1 dur_l2 dur_l3 dur_l4 dur_l12
}
gen double flag = dur_l1 > 0.07 if !missing(dur_l1)
gen double minus = 1 - flag
foreach k in 1 2 3 4 12 {
    gen double plus`k' = flag*dur_l`k'
    gen double minus`k' = (1-flag)*dur_l`k'
}
regress dur flag plus1 plus2 plus3 plus4 plus12 minus minus1 minus2 minus3 minus4 minus12, noconstant
pex sec7_433_tar
regress dur flag plus1 plus2 plus3 minus2 minus3 dur_l12, noconstant
pex sec7_433_tar2

* pages 436-438: Taylor rule
import delimited using "$csv/taylor.csv", clear asdouble
gen t = _n
tsset t
gen double ffr_l1 = L.ffr_q
gen double pilag1 = L.pi
gen double pilag2 = L2.pi
gen double gaplag1 = L.rt_ygap
gen double gaplag2 = L2.rt_ygap
regress ffr_q pi rt_ygap ffr_l1 if t >= 3
pex sec7_436_ols
nlcom _b[pi]/(1 - _b[ffr_l1])
psc sec7_436_longrun r(b)[1,1]
foreach v in pilag1 pilag2 gaplag1 gaplag2 {
    pthresh sec7_436_thresh_`v' ffr_q `v' 0.15 pi rt_ygap ffr_l1 if t >= 3
    if "`v'" == "pilag2" scalar thp2 = scalar(pthresh_c)
}
regress ffr_q pi rt_ygap ffr_l1 if t >= 3 & pilag2 > scalar(thp2)
pex sec7_436_high
regress ffr_q pi rt_ygap ffr_l1 if t >= 3 & pilag2 <= scalar(thp2)
pex sec7_436_low


* pages 449-452: LSTAR
import delimited using "$csv/lstar.csv", clear asdouble
gen t = _n
tsset t
pdescr sec7_449_stats y
gen double y_l1 = L.y
regress y y_l1
pex sec7_449_ar1
local a0 = _b[_cons]
local a1 = _b[y_l1]
estat ovtest
psc sec7_449_reset r(F)
foreach d in 1 2 {
    capture drop n1 n2 n3
    forvalues k = 1/3 {
        gen double n`k' = y_l1*(L`d'.y)^`k'
    }
    regress y y_l1 n1 n2 n3
    pex sec7_449_star_d`d'
    test n1 n2 n3
    ptest sec7_449_star_d`d'_f
    test n2 n3
    ptest sec7_449_star_d`d'_h12
    test n3
    ptest sec7_449_star_d`d'_h03
}
quietly summarize y
local c0 = r(mean)
local g0 = 2/r(sd)
nl (y = {a0} + {a1}*y_l1 + ({b0} + {b1}*y_l1)/(1 + exp(-`g0'*(y_l1 - `c0')))) if !missing(y_l1), initial(a0 `a0' a1 `a1' b0 `a0' b1 `a1') eps(1e-12)
pall sec7_449_lstar_fixed
local s0 = _b[/a0]
local s1 = _b[/a1]
local s2 = _b[/b0]
local s3 = _b[/b1]
nl (y = {a0} + {a1}*y_l1 + ({b0} + {b1}*y_l1)/(1 + exp(-{g}*(y_l1 - {c})))) if !missing(y_l1), initial(a0 `s0' a1 `s1' b0 `s2' b1 `s3' g `g0' c `c0') eps(1e-12)
pall sec7_449_lstar

* pages 470-472: lstarbreak
import delimited using "$csv/lstarbreak.csv", clear asdouble
gen t = _n
tsset t
gen double d1 = t > 52
gen double d2 = t > 91
gen double d3 = t > 103
gen double d4 = t > 142
regress y d1 d2 d3 d4
pex sec7_472_dummies
gen double y_l1 = L.y
regress y y_l1
pex sec7_472_ar1
local a0 = _b[_cons]
local a1 = _b[y_l1]
predict double resid if e(sample), residuals
gen double time = t
gen double t2 = t^2
gen double t3 = t^3
regress resid y_l1 time t2 t3
pex sec7_472_aux
test time t2 t3
ptest sec7_472_aux_f
nl (y = {a0} + {a1}*y_l1 + {b0}/(1 + exp(-{g}*(time - {c})))) if !missing(y_l1), initial(a0 `a0' a1 `a1' b0 `a0' g 1 c 75) eps(1e-12)
pall sec7_472_lstar

* page 473: terrorist casualties
import delimited using "$csv/terror_types.csv", clear asdouble
gen t = _n
tsset t
gen double x = casualities
gen double x_l1 = L.x
gen double x_l2 = L2.x
gen double x_l3 = L3.x
regress x x_l1 x_l2 x_l3
pex sec7_473_linear
pnum sec7_473_linear_ic aic e(N)*ln(e(rss))+2*4 sbc e(N)*ln(e(rss))+4*ln(e(N))
pthresh sec7_473_thresh x x_l1 0.15 x_l1 x_l2 x_l3
gen double flag = x_l1 >= 38 if !missing(x_l1)
gen double minus_0 = 1 - flag
forvalues k = 1/3 {
    gen double plus_`k' = flag*x_l`k'
    gen double minus_`k' = (1-flag)*x_l`k'
}
regress x flag plus_1 plus_2 plus_3 minus_0 minus_1 minus_2 minus_3, noconstant
pex sec7_473_tar
regress x plus_1 minus_1 minus_2 minus_3, noconstant
pex sec7_473_tar_r
predict double e if e(sample), residuals
plb sec7_473_tar_r_q e 4 4 8 12

parity_close
