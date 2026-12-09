* Pfaff, Chapter 8 (listings 8-1 to 8-13): Johansen tests, restrictions and
* VECMs (UK PPP/UIP tests with and without the book's dummies, the restricted
* UK models and the Danish data without them; Canada).
* The SVEC of listings 8-14 to 8-17 has no Stata command.
clear all
do pf_setup.do
parity_open ch08

* 8.1 UK PPP/UIP without dummies
import delimited using "$csv/UKpppuip.csv", clear asdouble
tsset obs
vecrank p1 p2 e12 i1 i2, lags(2) max
pjo ex8_1_trace_nodum
* the book's model: urca's centred seasonal dummies (from the first observation) and the oil dummies
generate double sd1 = (mod(_n-1,4)==0) - 0.25
generate double sd2 = (mod(_n-1,4)==1) - 0.25
generate double sd3 = (mod(_n-1,4)==2) - 0.25
vecrank p1 p2 e12 i1 i2, lags(2) sindicators(sd1 sd2 sd3 doilp0 doilp1) max
pjo ex8_1_trace_dum
vec p1 p2 e12 i1 i2, lags(2) rank(2)
estimates store unres
local llu = e(ll)
psc ex8_2_ll e(ll)
pbeta ex8_2_beta
foreach x in p1 p2 e12 i1 i2 {
    pex ex8_2_`x', eq(D_`x')
}

* 8.2 restricted models and LR tests
capture program drop plr
program define plr
    args id llu df
    local chi2 = 2*(`llu' - e(ll))
    pnum `id' chi2 `chi2' df `df' p chi2tail(`df',`chi2')
end
constraint define 1 [D_p2]L._ce1 = 0
constraint define 2 [D_p2]L._ce2 = 0
vec p1 p2 e12 i1 i2, lags(2) rank(2) aconstraints(1 2)
plr ex8_3_A1 `llu' 2
constraint define 3 [D_i2]L._ce1 = 0
constraint define 4 [D_i2]L._ce2 = 0
vec p1 p2 e12 i1 i2, lags(2) rank(2) aconstraints(3 4)
plr ex8_3_A2 `llu' 2
* H31: both vectors in span{(1,-1,-1,0,0), e4, e5}
constraint define 11 [_ce1]p1 = 1
constraint define 12 [_ce1]p2 = -1
constraint define 13 [_ce1]e12 = -1
constraint define 14 [_ce1]i1 = 0
constraint define 15 [_ce2]p1 = 0
constraint define 16 [_ce2]p2 = 0
constraint define 17 [_ce2]e12 = 0
constraint define 18 [_ce2]i1 = 1
vec p1 p2 e12 i1 i2, lags(2) rank(2) bconstraints(11/18)
plr ex8_4_H31 `llu' 4
* H32, H51, H52: the switching algorithm creeps; iterate until the log
* likelihood stops changing (default 300 iterations stop 1e-3 short)
* H32: i1 and i2 enter as i1 - i2
constraint define 21 [_ce1]p1 = 1
constraint define 22 [_ce1]p2 = 0
constraint define 23 [_ce1]i1 + [_ce1]i2 = 0
constraint define 24 [_ce2]p1 = 0
constraint define 25 [_ce2]p2 = 1
constraint define 26 [_ce2]i1 + [_ce2]i2 = 0
vec p1 p2 e12 i1 i2, lags(2) rank(2) bconstraints(21/26) iterate(20000) ltolerance(1e-12) nolog
display "H32 by vec (not converged): chi2 = " 2*(`llu' - e(ll))
* H51: (1,-1,-1,0,0) is a cointegrating vector
constraint define 31 [_ce1]p1 = 1
constraint define 32 [_ce1]p2 = -1
constraint define 33 [_ce1]e12 = -1
constraint define 34 [_ce1]i1 = 0
constraint define 35 [_ce1]i2 = 0
constraint define 36 [_ce2]p1 = 0
constraint define 37 [_ce2]i1 = 1
vec p1 p2 e12 i1 i2, lags(2) rank(2) bconstraints(31/37) iterate(20000) ltolerance(1e-12) nolog
plr ex8_5_H51 `llu' 3
* H52: (0,0,0,1,-1) is a cointegrating vector
constraint define 41 [_ce1]p1 = 0
constraint define 42 [_ce1]p2 = 0
constraint define 43 [_ce1]e12 = 0
constraint define 44 [_ce1]i1 = 1
constraint define 45 [_ce1]i2 = -1
constraint define 46 [_ce2]p1 = 1
constraint define 47 [_ce2]i1 = 0
vec p1 p2 e12 i1 i2, lags(2) rank(2) bconstraints(41/47) iterate(20000) ltolerance(1e-12) nolog
display "H52 by vec (not converged): chi2 = " 2*(`llu' - e(ll))

* H32 and H52 by Johansen's closed form (the switching algorithm of vec,
* bconstraints() has not converged after 20000 iterations; H31 and H51 are
* checked both ways)
do jolr.mata
generate double dp1 = D.p1
generate double dp2 = D.p2
generate double de12 = D.e12
generate double di1 = D.i1
generate double di2 = D.i2
foreach v in p1 p2 e12 i1 i2 {
    generate double l`v' = L.`v'
    generate double ld`v' = LD.`v'
}
mark touse
markout touse dp1 lp1 ldp1
mata:
S00 = S01 = S11 = .
T = .
jo_moments("dp1 dp2 de12 di1 di2", "lp1 lp2 le12 li1 li2", "ldp1 ldp2 lde12 ldi1 ldi2", S00, S01, S11, T)
E = I(5)
st_matrix("H31", jo_blr(S00, S01, S11, T, ((1,-1,-1,0,0)', E[.,4], E[.,5]), 2))
st_matrix("H32", jo_blr(S00, S01, S11, T, (E[.,1], E[.,2], E[.,3], (0,0,0,1,-1)'), 2))
st_matrix("H51", jo_bh5(S00, S01, S11, T, (1,-1,-1,0,0)', 2))
st_matrix("H52", jo_bh5(S00, S01, S11, T, (0,0,0,1,-1)', 2))
end
matrix list H31
matrix list H51
foreach h in H32 H52 {
    local id = cond("`h'"=="H32", "ex8_4_H32", "ex8_5_H52")
    pnum `id' chi2 `h'[1,1] df `h'[1,2] p chi2tail(`h'[1,2],`h'[1,1])
}

* 8.3 Danish money demand without seasonal dummies
import delimited using "$csv/denmark.csv", clear asdouble
tsset obs
vecrank lrm lry ibo ide, lags(2) trend(rconstant) max
pjo ex8_7_denmark_nodum

* 8.4 Canada: ADF tests
import delimited using "$csv/Canada.csv", clear asdouble
tsset obs
dfuller prod, trend lags(2)
pnum ex8_9_adf prod_ct_2 r(Zt)
dfuller D.prod, lags(1)
pnum ex8_9_adf dprod_c_1 r(Zt)
dfuller e, trend lags(2)
pnum ex8_9_adf e_ct_2 r(Zt)
dfuller D.e, lags(1)
pnum ex8_9_adf de_c_1 r(Zt)
dfuller u, lags(1)
pnum ex8_9_adf U_c_1 r(Zt)
dfuller D.u, noconstant lags(0)
pnum ex8_9_adf dU_n_0 r(Zt)
dfuller rw, trend lags(4)
pnum ex8_9_adf rw_ct_4 r(Zt)
dfuller D.rw, lags(3)
pnum ex8_9_adf drw_c_3 r(Zt)
dfuller D.rw, lags(0)
pnum ex8_9_adf drw_c_0 r(Zt)

* 8.5 lag order, VARs, normality
generate t = _n
varsoc prod e u rw, maxlag(8) exog(t)
matrix S = r(stats)
forvalues r = 1/`=rowsof(S)' {
    local lag = S[`r',1]
    pnum ex8_10_varselect LL_`lag' S[`r',2]
    if `lag' > 0 pnum ex8_10_varselect LR_`lag' S[`r',3]
    pnum ex8_10_varselect FPE_`lag' S[`r',6] AIC_`lag' S[`r',7] HQIC_`lag' S[`r',8] SBIC_`lag' S[`r',9]
}
forvalues p = 1/3 {
    * StatsPAI and vars count the trend from 1 at the first estimation quarter
    replace t = _n - `p'
    var prod e u rw, lags(1/`p') exog(t)
    foreach x in prod e u rw {
        local X = cond("`x'"=="u","U","`x'")
        pex ex8_11_p`p'ct_`X', eq(`x')
    }
    varnorm, jbera skewness kurtosis
    foreach m in jb skewness kurtosis {
        matrix N = r(`m')
        local tn = cond("`m'"=="jb","jarque-bera","`m'")
        local c = cond("`m'"=="jb", 1, colnumb(N, "chi2"))
        local i = 0
        foreach x in prod e U rw ALL {
            local ++i
            pnum ex8_11_p`p'ct_norm chi2_`tn'_`x' N[`i',`c']
        }
    }
}

* 8.6 Johansen with a restricted trend; the VECM
vecrank prod e u rw, lags(3) trend(rtrend) max
pjo ex8_12_K3
vecrank prod e u rw, lags(2) trend(rtrend) max
pjo ex8_12_K2
vec rw prod e u, lags(3) rank(1) trend(rtrend)
pbeta ex8_13_beta
foreach x in rw prod e u {
    local X = cond("`x'"=="u","U","`x'")
    pex ex8_13_`X', eq(D_`x')
}

parity_close
