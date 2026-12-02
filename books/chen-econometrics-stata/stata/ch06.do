* 陈强《计量经济学及Stata应用》2e, Chapter 6 -- Large-sample OLS
* (Chapter_06.do): the sampling distribution of the mean (6.4), returns to
* scale of electricity generation in nerlove.dta (6.10) and the OLS estimator
* with chi-squared errors (6.11).
* The simulations use the draws of cq_sim.py (mc_ch06_*.csv, stacked by
* replication), since Stata's and NumPy's random numbers differ; cqmcrun runs
* the book's program on each replication as simulate does, with the book's
* sample sizes and 10,000 replications. The book only draws histograms of
* the estimates; their summary statistics are exported.
* Dropped: 6.1, 6.2, 6.5 and 6.6 (graphs only), hist, kdensity.
clear all
do cq_setup.do
parity_open ch06

* 6.4
program onesample,rclass
  * drop _all; set obs 30; gen x=runiform()
  sum x `0'
  return scalar mean_sample=r(mean)
end
set more off
* simulate xbar=r(mean_sample),seed(101) reps(10000) nodots: onesample
import delimited "$cq/mc_ch06_mean.csv", asdouble clear
cqmcrun onesample, reps(10000) n(30) stats(mean_sample) chunk(500)
rename mean_sample xbar
psum sec6_4_xbar xbar

* 6.10
use "$cq/nerlove.dta",clear
reg lntc lnq lnpl lnpk lnpf
pex sec6_10_ols
display 1/_b[lnq]
psc sec6_10_scale 1/_b[lnq]
test lnq=1
pnum sec6_10_test F r(F) p r(p)

reg lntc lnq lnpl lnpk lnpf,r
pex sec6_10_robust
test lnq=1
pnum sec6_10_robust_test F r(F) p r(p)

* 6.11
program chi2data,rclass
  * drop _all; set obs n; gen x = rchi2(1); gen y = 1 + 2*x + rchi2(10)-10
  * (y is generated below, once for every replication)
  reg y x `0'
  return scalar b=_b[x]
end
foreach n in 20 100 1000 {
    * simulate bhat=r(b),reps(10000) seed(10101) nodots:chi2data_`n'
    import delimited "$cq/mc_ch06_chi2_`n'.csv", asdouble clear
    gen y = 1 + 2*x + c - 10
    cqmcrun chi2data, reps(10000) n(`n') stats(b) chunk(`=max(50, 20000/`n')')
    rename b bhat
    sum bhat
    psum sec6_11_n`n' bhat
}

parity_close
