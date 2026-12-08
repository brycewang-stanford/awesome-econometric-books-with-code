* Regression Analysis of Count Data (2nd ed.), Chapter 12 -- Stata reference
* run of racd12.do. The data and the random numbers of the sampler are
* NumPy's (python ch12_bayesian.py writes them to the cache); the Mata loop
* is the authors' with rnormal() and runiform() replaced by those numbers.
* The draws are stored as double (the authors use float). StatsPAI's own
* sampler is compared with bayes: poisson under the same prior. Left out: graphs.
clear all
do racd_setup.do
parity_open ch12

import delimited using "$racd/sim_ch12_mh.csv", clear asdouble
mata: E = st_data(., ("e1", "e2"))
mata: U = st_data(., "u")
import delimited using "$racd/sim_ch12.csv", clear asdouble
generate cons = 1
poisson y x
pex sec12_4_poisson

global s1 10000
global s0 10000
global sdscale 0.25
mata
  st_view(y=., ., "y")
  st_view(X=., ., ("cons", "x"))
  n = rows(X)
  k = cols(X)
  ones = J(n,1,1)
  s0 = $s0
  s1 = $s1
  s = s0+s1
  b_all = J(k,s1,0)
  accept_all = J(1,s1,0)
  bdraw = J(k,1,0)
  lpostdraw = -1*10^10
  for (irep=1; irep<=s; irep++) {
     bcandidate = bdraw + $sdscale*E[irep,.]'
     Xb = X*bcandidate
     lpostcandidate = ones'(-exp(Xb) + y:*Xb)
     laccprobability = lpostcandidate - lpostdraw
     accept = 0
     if ( ln(U[irep]) < laccprobability ) {
       lpostdraw = lpostcandidate
       bdraw = bcandidate
       accept = 1
       }
    if (irep>s0) {
        j = irep-s0
        b_all[.,j] = bdraw
        accept_all[.,j] = accept
    }
  }
  beta = b_all'
  accept = accept_all'
  stata("set obs $s1")
  st_addvar("double", ("beta1", "beta2", "accept"))
  st_store(., ("beta1", "beta2"), beta)
  st_store(., ("accept"), accept)
end

psum sec12_4_post beta1 beta2
centile beta1, centile(2.5 97.5)
scalar c1lo = r(c_1)
scalar c1hi = r(c_2)
centile beta2, centile(2.5 97.5)
file write pfile "sec12_4_centiles,beta1_2.5," %21.0g (c1lo) ",0" _n
file write pfile "sec12_4_centiles,beta1_97.5," %21.0g (c1hi) ",0" _n
file write pfile "sec12_4_centiles,beta2_2.5," %21.0g (r(c_1)) ",0" _n
file write pfile "sec12_4_centiles,beta2_97.5," %21.0g (r(c_2)) ",0" _n
rename beta2 b
generate s = _n
tsset s
pacf sec12_4_acf b 20
quietly summarize accept
psc sec12_4_accept r(mean)
regress b
pex sec12_4_mean_ols
newey b, lag(40)
pex sec12_4_mean_newey

* StatsPAI's own sampler is compared with bayes: under the same prior
import delimited using "$racd/sim_ch12.csv", clear asdouble
bayes, prior({y:x _cons}, normal(0, 100)) mcmcsize(20000) burnin(5000) rseed(10101): poisson y x
pmcmc sec12_4_bayes

parity_close
