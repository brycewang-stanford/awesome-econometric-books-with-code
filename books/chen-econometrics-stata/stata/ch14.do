* 陈强《计量经济学及Stata应用》2e, Chapter 14 -- Unit roots and cointegration
* (Chapter_14.do): the OLS estimate of a unit root and a spurious regression by
* simulation (14.4), Dickey-Fuller tests on the Nelson-Plosser data (14.6) and
* the Johansen analysis of money demand in mpyr.dta (14.9).
* The simulations use the draws of cq_sim.py (mc_ch14_randwalk.csv: 1,000
* walks of 1,000 steps; sim_ch14_spurious.csv: two walks of 10,000 steps),
* since Stata's and NumPy's random numbers differ. The book plots the density
* of the 1,000 estimates; their summary statistics are exported.
* Dropped: kdensity, line, tsline (graphs; 14.7 is a graph only), the
* calculator line di 12*(62/100)^(1/4), and the graph of vecstable (its
* moduli are exported).
clear all
do cq_setup.do
parity_open ch14

* 14.4
program randwalk,rclass
  * drop _all; set obs 1000; gen eps=rnormal(); gen y=sum(eps); gen t=_n; tsset t
  * (y and the time setting are made below, once for every replication)
  reg y L.y `0'
  return scalar b1=_b[L.y]
end
* simulate beta=r(b1),seed(10101) reps(1000): randwalk
import delimited "$cq/mc_ch14_randwalk.csv", asdouble clear
bysort rep (i): gen y=sum(eps)
tsset rep i
cqmcrun randwalk, reps(1000) n(1000) stats(b1) chunk(50)
rename b1 beta
psum sec14_4_beta beta

drop _all
* set obs 10000; set seed 1234; gen u=rnormal(); set seed 12345; gen v=rnormal()
import delimited "$cq/sim_ch14_spurious.csv", asdouble clear
gen y=sum(u)
gen x=sum(v)
reg y x
pex sec14_4_spurious
pnum sec14_4_spurious_fit r2 e(r2) F e(F)
reg u v
pex sec14_4_iid
pnum sec14_4_iid_fit r2 e(r2) F e(F)
gen t=_n

* 14.6
use "$cq/nelson_plosser.dta",clear
dfuller lrgnp,trend
pnum sec14_6_df1 Zt r(Zt) p r(p) N r(N)
pnum sec14_6_df1_cv cv1 r(cv_1) cv5 r(cv_5) cv10 r(cv_10)
dfuller lrgnp,lags(9) trend reg
pnum sec14_6_df9 Zt r(Zt) p r(p) N r(N)
pnum sec14_6_df9_cv cv1 r(cv_1) cv5 r(cv_5) cv10 r(cv_10)
prtab sec14_6_df9_reg r(table) r(N)
dfuller lrgnp,lags(1) trend reg
pnum sec14_6_df2 Zt r(Zt) p r(p) N r(N)
pnum sec14_6_df2_cv cv1 r(cv_1) cv5 r(cv_5) cv10 r(cv_10)
prtab sec14_6_df2_reg r(table) r(N)
dfuller d.lrgnp
pnum sec14_6_dfd Zt r(Zt) p r(p) N r(N)
pnum sec14_6_dfd_cv cv1 r(cv_1) cv5 r(cv_5) cv10 r(cv_10)

dfuller lun,lags(3) reg
pnum sec14_6_dfun Zt r(Zt) p r(p) N r(N)
pnum sec14_6_dfun_cv cv1 r(cv_1) cv5 r(cv_5) cv10 r(cv_10)
prtab sec14_6_dfun_reg r(table) r(N)

* 14.9
use "$cq/mpyr.dta",clear
varsoc logmr logy r
matrix S = r(stats)
forvalues j = 1/5 {
    local l = `j' - 1
    pnum sec14_9_varsoc LL`l' S[`j',2] FPE`l' S[`j',6] AIC`l' S[`j',7] HQIC`l' S[`j',8] SBIC`l' S[`j',9]
    if `l' > 0 pnum sec14_9_varsoc LR`l' S[`j',3] p`l' S[`j',5]
}
pnum sec14_9_varsoc N r(N)
vecrank logmr logy r,lags(2) trend(trend) max
matrix T = e(trace)
matrix M = e(max)
matrix L = e(lambda)
matrix LL = e(ll)
forvalues j = 1/3 {
    pnum sec14_9_trace r`=`j'-1' T[1,`j']
    pnum sec14_9_maxeig r`=`j'-1' M[1,`j']
    pnum sec14_9_eigen l`j' L[1,`j']
}
forvalues j = 1/4 {
    pnum sec14_9_vecrank_ll r`=`j'-1' LL[1,`j']
}
pnum sec14_9_rank trace e(k_ce95)
vec logmr logy r,lags(2) rank(1)
pall sec14_9_vec
matrix B = e(beta)
matrix VB = e(V_beta)
forvalues j = 2/3 {
    local nm : word `j' of logmr logy r
    file write pfile "sec14_9_beta,`nm'," %21.0g (B[1,`j']) "," %21.0g (sqrt(VB[`j',`j'])) _n
}
pnum sec14_9_beta_cons cons B[1,4]
pnum sec14_9_vec_fit ll e(ll) detsig e(detsig_ml) aic e(aic) hqic e(hqic) sbic e(sbic)

veclmar
matrix LM = r(lm)
forvalues j = 1/2 {
    pnum sec14_9_veclmar chi2_`j' LM[`j',2] df_`j' LM[`j',3] p_`j' LM[`j',4]
}
vecstable
matrix MOD = r(Modulus)
forvalues j = 1/6 {
    pnum sec14_9_vecstable mod`j' MOD[1,`j']
}

reg logmr logy r
pex sec14_9_ols

parity_close
