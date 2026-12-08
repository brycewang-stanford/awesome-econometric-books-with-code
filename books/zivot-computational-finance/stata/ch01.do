* Zivot, Introduction to Computational Finance and Financial Econometrics
* with R, Chapter 1 (ch01.do). Run from this folder after python zcf_data.py.
clear all
do zcf_setup.do
parity_open ch01

* 1.1 future value, doubling time, compounding, effective annual rate
scalar V = 1000
scalar R = 0.03
local args fv1 V*(1+R) fv5 V*(1+R)^5 fv10 V*(1+R)^10
forvalues j = 1/10 {
    local args `args' n`j' ln(2)/ln(1+`j'/100)
}
pnum ex1_1_fv `args'
scalar R = 0.1
local args
local k = 0
foreach m in 1 2 4 356 10000 {
    local ++k
    local args `args' fv`k' V*(1+R/`m')^`m'
}
local args `args' fvcont V*exp(R)
local k = 0
foreach m in 1 2 4 356 10000 {
    local ++k
    local args `args' ra`k' (1+R/`m')^`m'-1
}
pnum ex1_1_comp `args' racont exp(R)-1

* 1.2 simple and cc returns
scalar R1 = (85-80)/80
scalar R0 = (90-85)/85
pnum ex1_2_ret R0 R0 R1 R1 R2m (1+R1)*(1+R0)-1 r0 ln(1+R0) r2m ln(1+R1)+ln(1+R0) dp2 ln(90)-ln(80)

* 1.3 portfolios
scalar V0 = 10*85 + 10*30
scalar xm = 10*85/V0
scalar xs = 10*30/V0
scalar Rp = xm*(90/85-1) + xs*(28/30-1)
pnum ex1_3_two Rp Rp ctr_msft xm*(90/85-1) ctr_sbux xs*(28/30-1) V1 V0*(1+Rp)

matrix VA = 100*(5, 7, 6, 7)
matrix VB = 50*(10, 11, 12, 8)
local args
forvalues t = 1/3 {
    local args `args' RA`t' VA[1,`t'+1]/VA[1,`t']-1
}
forvalues t = 1/3 {
    local args `args' RB`t' VB[1,`t'+1]/VB[1,`t']-1
}
forvalues t = 1/3 {
    local args `args' Rp`t' (VA[1,`t'+1]+VB[1,`t'+1])/(VA[1,`t']+VB[1,`t'])-1
}
forvalues t = 1/4 {
    local args `args' xA`t' VA[1,`t']/(VA[1,`t']+VB[1,`t'])
}
pnum ex1_3_norebal `args'

* constant weights: 500 in each, rebalanced to 50/50 every period
scalar a = 500
scalar b = 500
local args Vp1 1000
local rets
forvalues t = 1/3 {
    scalar vold = a + b
    scalar a = a*(VA[1,`t'+1]/VA[1,`t'])
    scalar b = b*(VB[1,`t'+1]/VB[1,`t'])
    scalar vnew = a + b
    scalar vp`t' = vnew
    scalar rp`t' = vnew/vold - 1
    scalar a = vnew/2
    scalar b = vnew/2
    local k = `t' + 1
    local args `args' Vp`k' vp`t'
    local rets `rets' Rp`t' rp`t'
}
pnum ex1_3_const `args' `rets'

* 1.4 data: mean of daily MSFT prices, monthly prices and returns
zprices msft sbux
quietly summarize MSFT
psc ex1_4_mean r(mean)

zprices msft sbux, monthly
local n = _N
pnum ex1_4_monthly n `n' msft1 MSFT[1] msft2 MSFT[2] sbux1 SBUX[1] sbux2 SBUX[2] msftlast MSFT[_N] sbuxlast SBUX[_N]
zret MSFT SBUX
quietly summarize R_SBUX
local mRs = r(mean)
quietly summarize r_SBUX
local mrs = r(mean)
pnum ex1_4_returns Rs1 R_SBUX[1] Rs2 R_SBUX[2] Rs3 R_SBUX[3] rs1 r_SBUX[1] rs2 r_SBUX[2] rs3 r_SBUX[3] ///
    Rm1 R_MSFT[1] Rm2 R_MSFT[2] Rm3 R_MSFT[3] meanRs `mRs' meanrs `mrs'

* 1.4.3 equally weighted portfolio: rebalanced monthly and buy and hold
gen double eq = 0.5*R_MSFT + 0.5*R_SBUX
gen double gm = sum(ln(1 + R_MSFT))
gen double gs = sum(ln(1 + R_SBUX))
gen double val = 0.5*exp(gm) + 0.5*exp(gs)
gen double bh = val/cond(_n == 1, 1, val[_n-1]) - 1
quietly summarize eq
local meq = r(mean)
quietly summarize bh
local mbh = r(mean)
pnum ex1_4_port eq1 eq[1] eq2 eq[2] eq3 eq[3] eqmean `meq' bh1 bh[1] bh2 bh[2] bh3 bh[3] bhmean `mbh' bhlast bh[_N]

parity_close
