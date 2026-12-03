* Baum, IMEUS 2e, Chapter 4 -- linear regression (author's ch4.do).
* Numbered ex4_1, ex4_2, ... in the order of the do-file. Graphs, describe,
* notes, estimates/etable display and list commands are left out.
clear all
do bm_setup.do
parity_open ch04

use "$wu/nlsw88", clear
replace grade = . if grade<6
psumm ex4_1 age grade wage hours ttl_exp tenure

quietly summarize wage, detail
pnum ex4_2 p1 r(p1) p5 r(p5) p10 r(p10) p25 r(p25) p50 r(p50) p75 r(p75) p90 r(p90) p95 r(p95) p99 r(p99) skewness r(skewness) kurtosis r(kurtosis)

generate lwage = log(wage)
psumm ex4_3 lwage

* table (result) (race), stat(mean wage) stat(sd wage) stat(p50 wage)
forvalues r = 1/3 {
    quietly summarize wage if race == `r', detail
    pnum ex4_4 mean`r' r(mean) sd`r' r(sd) p50_`r' r(p50) n`r' r(N)
}

regress wage ttl_exp tenure grade i.(race south smsa union)
pex ex4_5
estat ic
matrix S = r(S)
pnum ex4_6 ll S[1,3] aic S[1,5] bic S[1,6]
quietly regress, beta
matrix B = e(beta)
pmat ex4_7 B
estat vif
forvalues j = 1/8 {
    pnum ex4_8 vif`j' r(vif_`j')
}

quietly regress wage ttl_exp tenure grade i.(race south smsa union)
pex ex4_9
pnum ex4_9_fit r2_a e(r2_a) rmse e(rmse)
quietly regress wage ttl_exp grade age i.(race south smsa union)
pex ex4_10
pnum ex4_10_fit r2_a e(r2_a) rmse e(rmse)
quietly regress wage ttl_exp tenure married i.(race south union)
pex ex4_11
pnum ex4_11_fit r2_a e(r2_a) rmse e(rmse)
quietly regress wage ttl_exp grade c_city i.(race south union)
pex ex4_12
pnum ex4_12_fit r2_a e(r2_a) rmse e(rmse)

quietly regress wage ttl_exp tenure grade i.(race south smsa union)
test ttl_exp
ptest ex4_13
test ttl_exp = 0.33
ptest ex4_14
test 1.south + 1.smsa = 0.7
ptest ex4_15
lincom 1.south + 1.smsa
plc ex4_15_lc
test grade = 10 * tenure
ptest ex4_16

constraint def 1 1.south + 1.smsa = 0.7
cnsreg wage ttl_exp tenure grade i.(race south smsa union), constraints(1)
pex ex4_17

quietly regress wage ttl_exp tenure grade i.(race south smsa union)
test 2.race 3.race
ptest ex4_18
testparm i.race
ptest ex4_19
test (2.race 3.race) (grade = 10 * tenure)
ptest ex4_20
testnl _b[ttl_exp] * _b[grade] = 0.1
ptest ex4_21 chi2
nlcom _b[ttl_exp] * _b[grade]
pnl ex4_21_nl

quietly regress wage ttl_exp tenure grade south smsa union
nnest hours tenure grade union
pnum ex4_22 J_m1 r(tcm1) J_m2 r(tcm2) cox_m1 r(qm1) cox_m2 r(qm2) n r(nobsm1)

quietly regress wage ttl_exp if _n <= 100
pex ex4_23
predict double xb if e(sample)
predict double stdpred if e(sample), stdp
scalar tval = invttail(e(df_r),0.025)
generate double uplim = xb + tval * stdpred
generate double lowlim = xb - tval * stdpred
psumm ex4_23_pi stdpred uplim lowlim

use "$wu/nlsw88", clear
quietly regress wage ttl_exp tenure grade i.(south smsa union)
pex ex4_24
margins south
pmg ex4_25
margins south#union
pmg ex4_26
margins, at(grade=(8 12 14 16 18))
pmg ex4_27
margins smsa, at(grade=(8 12 14 16 18))
pmg ex4_28

regress wage i.union##c.ttl_exp tenure c.grade##c.grade i.(race south smsa)
pex ex4_29
quietly margins, at(ttl_exp=(6 9 13 15 18) grade=(8 12 14 16 18))
pmg ex4_30
margins, dydx(*)
pmg ex4_31
margins, dydx(ttl_exp) over(union) post
pmg ex4_32
test 0.union == 1.union
ptest ex4_32_test

quietly regress wage i.union##c.ttl_exp tenure c.grade##c.grade i.(race south smsa)
margins, eyex(ttl_exp tenure grade)
pmg ex4_33
margins, over(industry)
pmg ex4_34

quietly regress wage i.union##c.ttl_exp tenure c.grade##c.grade i.(race south smsa)
margins, dydx(grade) over(industry union)
pmg ex4_35

parity_close
