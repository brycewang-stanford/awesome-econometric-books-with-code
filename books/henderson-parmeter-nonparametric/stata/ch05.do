* Henderson and Parmeter, Chapter 5 -- Stata reference run for ch05_regression.py
* (the bootstrap multipliers come from <cache>/derived/ch05_wild.csv)
clear all
do anp_setup.do
parity_open ch05
set maxvar 10000

import delimited using "$der/ch05_wild.csv", clear asdouble
gen long id = _n
tempfile wild
save `wild'

hpdata
foreach v in y k h {
    bymean `v'
}
gen double k2 = k^2
gen double h2 = h^2
gen double kh = k*h
gen double rkh = sqrt(k*h)
gen long id = _n
merge 1:1 id using `wild', nogenerate assert(match)

* Cobb-Douglas by NLS
local cd (y = {a1=0.1}*k^{a2=0.9}*h^{a3=0.1})
nl `cd', eps(1e-12) iterate(1000)
pall ex5_2_cd
predict double cdfit
gen double cde = y - cdfit

* CES (micEconCES parameterisation), start (1, .5, .25, 1)
nl (y = {g=1}*({dl=0.5}*k^(-{r=0.25})+(1-{dl})*h^(-{r}))^(-{nu=1}/{r})), eps(1e-12) iterate(1000)
pall ex5_2_ces
psc ex5_2_ces_ssr e(rss)

* generalised quadratic and generalised Leontief
regress y k h k2 h2 kh
pex ex5_2_gq
predict double gqfit
gen double gqe = y - gqfit
gen double gq_sk = (_b[k] + 2*_b[k2]*k + _b[kh]*h)*(k/gqfit)
gen double gq_sh = (_b[h] + 2*_b[h2]*h + _b[kh]*k)*(h/gqfit)
gen double gq_rts = gq_sk + gq_sh
regress y k h rkh
pex ex5_2_gl
predict double glfit
gen double gle = y - glfit
gen double gl_sk = (_b[k] + _b[rkh]*sqrt(h)/(2*sqrt(k)))*(k/glfit)
gen double gl_sh = (_b[h] + _b[rkh]*sqrt(k)/(2*sqrt(h)))*(h/glfit)
gen double gl_rts = gl_sk + gl_sh

* shares and returns to scale: mean and R's quartiles
foreach m in gq gl {
    local args
    foreach s in sk sh rts {
        local nm = cond("`s'" == "sk", "k", cond("`s'" == "sh", "h", "rts"))
        quietly summarize `m'_`s'
        local args `args' `nm'_mean `r(mean)'
        foreach p in 25 50 75 {
            pq7 `m'_`s', p(`=`p'/100')
            local q = cond(`p' == 25, "q1", cond(`p' == 50, "q2", "q3"))
            local args `args' `nm'_`q' `r(q)'
        }
    }
    pnum ex5_2_`m'_shares `args'
}

* wild bootstrap, B = 399, on the shared multipliers
tempname cdb
matrix `cdb' = J(399, 3, .)
forvalues b = 1/399 {
    quietly {
        gen double ystar = cdfit + w`b'*cde
        nl (ystar = {a1=0.1}*k^{a2=0.9}*h^{a3=0.1}), eps(1e-12) iterate(1000)
        matrix `cdb'[`b', 1] = _b[/a2]
        matrix `cdb'[`b', 2] = _b[/a3]
        matrix `cdb'[`b', 3] = _b[/a2] + _b[/a3]
        replace ystar = gqfit + w`b'*gqe
        regress ystar k h k2 h2 kh
        predict double fb
        gen double gqk`b' = (_b[k] + 2*_b[k2]*k + _b[kh]*h)*(k/fb)
        gen double gqh`b' = (_b[h] + 2*_b[h2]*h + _b[kh]*k)*(h/fb)
        gen double gqr`b' = gqk`b' + gqh`b'
        drop fb
        replace ystar = glfit + w`b'*gle
        regress ystar k h rkh
        predict double fb
        gen double glk`b' = (_b[k] + _b[rkh]*sqrt(h)/(2*sqrt(k)))*(k/fb)
        gen double glh`b' = (_b[h] + _b[rkh]*sqrt(k)/(2*sqrt(h)))*(h/fb)
        gen double glr`b' = glk`b' + glh`b'
        drop fb ystar
    }
}
preserve
clear
svmat double `cdb', names(c)
quietly summarize c1
local s1 = r(sd)
quietly summarize c2
local s2 = r(sd)
quietly summarize c3
pnum ex5_2_cd_boot share_k `s1' share_h `s2' rts `r(sd)'
restore
foreach m in gq gl {
    foreach s in k h r {
        egen double se = rowsd(`m'`s'*)
        local nm = cond("`s'" == "r", "rts", "`s'")
        pvec ex5_2_`m'_se_`nm' se
        drop se
    }
}

parity_close
