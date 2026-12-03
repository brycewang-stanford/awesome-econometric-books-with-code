* Cameron and Trivedi, Chapter 7 -- hypothesis tests: Wald, LR and LM tests
* (mma07p1mltests.do), power (mma07p2power.do), a Monte Carlo study of the
* probit Wald test (mma07p3montecarlo.do) and the bootstrap (mma07p4boot.do).
clear all
do mma_setup.do
parity_open ch07

* ---- 7.4 Table 7.1: Wald, LR and LM tests in a Poisson model ----
infile y x2 x3 x4 using "$mma/mma07p1mltests.asc", clear
poisson y x2 x3 x4
pex ex7_1_unrestricted
estimates store unrest
local llu = e(ll)
* (A) x3 = 0, (B) x3 = x4 = 0, (C) x3 = x4, (D) b3/b4 = 1
test x3
psc ex7_1_wald_A r(chi2)
test x3 x4
psc ex7_1_wald_B r(chi2)
test x3 = x4
psc ex7_1_wald_C r(chi2)
testnl _b[x3]/_b[x4] = 1
psc ex7_1_wald_D r(chi2)
gen one = 1
gen x3plusx4 = x3 + x4
foreach h in A B C {
    if "`h'" == "A" local rhs x2 x4
    if "`h'" == "B" local rhs x2
    if "`h'" == "C" local rhs x2 x3plusx4
    poisson y `rhs'
    pex ex7_1_restricted_`h'
    psc ex7_1_lr_`h' -2*(e(ll) - `llu')
    capture drop yhat u s1-s4 tr1-tr4
    predict yhat
    gen u = y - yhat
    * LM test, direct: score' * (sum of yhat x x')^-1 * score
    matrix vecaccum g = u one x2 x3 x4, noconstant
    gen tr1 = sqrt(yhat)
    gen tr2 = sqrt(yhat)*x2
    gen tr3 = sqrt(yhat)*x3
    gen tr4 = sqrt(yhat)*x4
    matrix accum Vb = tr1 tr2 tr3 tr4, noconstant
    matrix LM = g*syminv(Vb)*g'
    psc ex7_1_lm_`h' LM[1,1]
    * LM test, auxiliary: N times the uncentered R2 of 1 on the scores
    gen s1 = u
    gen s2 = u*x2
    gen s3 = u*x3
    gen s4 = u*x4
    regress one s1 s2 s3 s4, noconstant
    psc ex7_1_lmaux_`h' e(N)*e(r2)
}

* ---- 7.6.3 power of a chi-squared(1) test against noncentrality lambda ----
foreach a in 01 05 10 {
    local cv = invchi2tail(1, `a'/100)
    pnum sec7_6_power_`a' lam0 1-nchi2(1,0,`cv') lam5 1-nchi2(1,5,`cv') lam10 1-nchi2(1,10,`cv') lam20 1-nchi2(1,20,`cv')
}

* ---- 7.7 Monte Carlo: probit with N = 40, 10,000 replications ----
* The draws (x and the latent error e) are the shared ones of mma_sim.py;
* y = 1(b2*x + e > 0) with b2 = 1 (size) and b2 = 2 (power).
import delimited using "$mma/mc_ch07_probit.csv", clear asdouble
sort rep i
gen y1 = (1*x + e > 0)
gen y2 = (2*x + e > 0)
tempname sim
tempfile res
postfile `sim' double(rep ymean b2hat seb2hat wald1 b2hat2 seb2hat2 wald2) using `res'
* (blocks of 100 replications are copied to a frame: -probit ... in- on the
* full 400,000-row dataset is slow)
gen int blk = ceil(rep/100)
forvalues k = 1/100 {
    capture frame drop blk
    frame put if blk == `k', into(blk)
    frame blk {
        forvalues j = 1/100 {
            local r = (`k' - 1)*100 + `j'
            local a = (`j' - 1)*40 + 1
            local b = `j'*40
            quietly summarize y1 in `a'/`b'
            scalar ym = r(mean)
            foreach s in 1 2 {
                scalar b`s' = .
                scalar s`s' = .
                capture quietly probit y`s' x in `a'/`b'
                if _rc == 0 {
                    if e(converged) == 1 {
                        scalar b`s' = _b[x]
                        scalar s`s' = _se[x]
                    }
                }
            }
            post `sim' (`r') (ym) (b1) (s1) ((b1-1)/s1) (b2) (s2) ((b2-1)/s2)
        }
    }
}
frame drop blk
postclose `sim'
use `res', clear
summarize ymean
local ymean = r(mean)
summarize seb2hat
local avese = r(mean)
local nvalid = r(N)
summarize b2hat
pnum sec7_7_mc_b1 ymean `ymean' mean_b2hat r(mean) sd_b2hat r(sd) mean_se `avese' n_valid `nvalid'
_pctile wald1, p(2.5 97.5)
pnum sec7_7_mc_wald_pct p2_5 r(r1) p97_5 r(r2)
gen abswald1 = abs(wald1)
_pctile abswald1, p(80 90 95 99)
pnum sec7_7_mc_abswald_pct p80 r(r1) p90 r(r2) p95 r(r3) p99 r(r4)
gen abswald2 = abs(wald2)
foreach a in 01 05 10 20 {
    local cv = invnormal(1 - `a'/200)
    quietly count if abswald1 > `cv' & !missing(abswald1)
    local s`a' = r(N)/`nvalid'
    quietly count if !missing(abswald2)
    local n2 = r(N)
    quietly count if abswald2 > `cv' & !missing(abswald2)
    local p`a' = r(N)/`n2'
    * asymptotic power against b2 = 2 from the noncentral chi-squared
    local lam = 0.5/(`avese'^2)
    local ap`a' = 1 - nchi2(1, `lam', invchi2tail(1, `a'/100))
}
pnum sec7_7_mc_size s01 `s01' s05 `s05' s10 `s10' s20 `s20'
pnum sec7_7_mc_power p01 `p01' p05 `p05' p10 `p10' p20 `p20' n_valid `n2'
pnum sec7_7_mc_asympt_power p01 `ap01' p05 `ap05' p10 `ap10' p20 `ap20'

* ---- 7.8 the bootstrap: probit with N = 40, 999 resamples ----
infile y x using "$mma/mma07p4boot.asc", clear
probit y x
pex sec7_8_probit
local b2est = _b[x]
local se2 = _se[x]
pbootw ch07_probit
tempname bb
tempfile bres
postfile `bb' double(b se) using `bres'
forvalues r = 1/999 {
    capture quietly probit y x [fweight=w`r']
    if _rc == 0 {
        if e(converged) == 1 post `bb' (_b[x]) (_se[x])
        else post `bb' (.) (.)
    }
    else post `bb' (.) (.)
}
postclose `bb'
use `bres', clear
summarize b
local sdb = r(sd)
local nb = r(N)
pnum sec7_8_boot nvalid `nb' se_boot `sdb' wald_boot (`b2est'-1)/`sdb'
_pctile b, p(2.5 97.5)
pnum sec7_8_boot_percentile_ci lo r(r1) hi r(r2)
* percentile-t: the bootstrap distribution of (b* - b)/se*
gen t = (b - `b2est')/se
_pctile t, p(2.5 97.5)
pnum sec7_8_boot_t_crit lo r(r1) hi r(r2) wald (`b2est'-1)/`se2'
* the book's other version: (b* - b)/se (the original standard error)
gen t0 = (b - `b2est')/`se2'
_pctile t0, p(2.5 97.5)
pnum sec7_8_boot_t0_crit lo r(r1) hi r(r2)

parity_close
