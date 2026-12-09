* Hardin and Hilbe (2018), Chapter 14 -- other count-data models (alternate.do).
* The simulated data sets are drawn in Python (hhsim.py) and read from CSV.
clear all
do hh_setup.do
parity_open ch14

* 14.2 zero-truncated models
import delimited using "$sim/ztp.csv", clear asdouble
poisson yp x1 x2, nolog
pex ex14_2_pois
poisson yp x1 x2 if yp>0, nolog
pex ex14_2_pois_pos
tpoisson yp x1 x2 if yp>0, nolog
pex ex14_2_tpois
* the book's trncregress (user-written), dist(poisson) ltrunc(0): the same model as tpoisson, ll(0)
use "$hh/medpar", clear
tpoisson los white hmo type2 type3, ll(0) nolog
pex ex14_2_trnc_poisson

* 14.3 zero-inflated models
import delimited using "$sim/zip_sim.csv", clear asdouble
zip yz x1 x2, inflate(x1 x2) nolog
pall ex14_3_zip
psc ex14_3_zip_ll e(ll)

import delimited using "$sim/zip_small.csv", clear asdouble
* the book fits this ZIP with its own ml evaluator (zipllf); zip is the same model
zip y x1 x2, inflate(x1 x3) nolog
pall ex14_3_zip_small

* 14.5 hurdle models: the book's Poisson-logit hurdle evaluator
import delimited using "$sim/hurdle.csv", clear asdouble
capture program drop HurdPoissLogitLL
program HurdPoissLogitLL
    args lnf beta1 beta2
    quietly {
        tempvar pi mu
        generate double `mu' = exp(`beta1')
        generate double `pi' = exp(`beta2')
        replace `lnf' = cond($ML_y1==0,              ///
            ln(`pi'/(1+`pi')),                       ///
            ln(1/(1+`pi')) -`mu' + $ML_y1 * `beta1'  ///
            - lngamma($ML_y1 + 1) - ln(1 - exp(-`mu')))
    }
end
ml model lf HurdPoissLogitLL (yz:yz=x1 x2) (logit:yzero=x1 x2)
ml maximize, search(on) nolog
pall ex14_5_hurdle
psc ex14_5_hurdle_ll e(ll)
logit yzero x1 x2, nolog
pex ex14_5_logit
tpoisson yz x1 x2 if yz>0, nolog
pex ex14_5_tpois
ml model lf HurdPoissLogitLL (yh:yh=x1 x2) (logit:yhzero=z1 z2)
ml maximize, search(on) nolog
pall ex14_5_hurdle2

* 14.6 negative binomial(P): the NB1 and NB2 starting fits
import delimited using "$sim/nbp.csv", clear asdouble
nbreg ynb1 x1 x2, dispersion(constant) nolog
pex ex14_6_nb1
psc ex14_6_nb1_delta e(delta)
nbreg ynb2 x1 x2, nolog
pex ex14_6_nb2
psc ex14_6_nb2_alpha e(alpha)
use "$hh/rwm5panel", clear
nbreg docvis outwork age female edlevel3 edlevel4, dispersion(constant) nolog
pex ex14_6_rwm_nb1
psc ex14_6_rwm_nb1_ll e(ll)
nbreg docvis outwork age female edlevel3 edlevel4, nolog
pex ex14_6_rwm_nb2
psc ex14_6_rwm_nb2_ll e(ll)

* 14.9 heterogeneous negative binomial: the NB2 and Poisson comparison fits
use "$hh/medpar", clear
nbreg los hmo white type2 type3 died, nolog
pex ex14_9_nbreg
psc ex14_9_nbreg_alpha e(alpha)
glm los hmo white type2 type3 died, family(poisson) nolog $tight
pglm ex14_9_poisson

* 14.10 the Poisson model of the azdrg112 data and its information criteria
use "$hh/azdrg112", clear
poisson los male age75 emergency, nolog
pex ex14_10_poisson
estat ic
matrix S = r(S)
pnum ex14_10_ic ll S[1,3] aic S[1,5] bic S[1,6]

* 14.13 finite mixture models: three Poisson classes
fmm 3, nolog: poisson los male emergency age75
pall ex14_13_fmm
psc ex14_13_fmm_ll e(ll)

import delimited using "$sim/fmm_nb.csv", clear asdouble
nbreg yfmm n1 n2 b1 b2, nolog
pex ex14_13_nbreg
psc ex14_13_nbreg_alpha e(alpha)

* 14.15 heaped data: the Poisson fit
import delimited using "$sim/heap.csv", clear asdouble
poisson y x1 x2, nolog
pex ex14_15_poisson

parity_close
