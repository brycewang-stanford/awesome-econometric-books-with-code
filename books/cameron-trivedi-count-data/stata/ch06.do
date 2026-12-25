* Regression Analysis of Count Data (2nd ed.), Chapter 6 -- Stata reference
* run of racd06p1.do - racd06p4.do. Finite mixtures use Stata 18's official
* fmm (the authors used Deb's user-written fmm). Hurdle models are fitted as
* their two parts (logit, and tnbreg / tpoisson on the positives). Left out:
* finite mixtures of negative binomials, the ml hurdle first parts, the NB1
* hurdle, the Monte Carlo of Table 6.18 and the graphs. The data of 6.6 are NumPy's draws (python ch06_empirical_illustrations.py).
clear all
do racd_setup.do
parity_open ch06

* 6.3 NMES office visits
use "$racd/racd06data1healthcare", clear
global XLIST EXCLHLTH POORHLTH NUMCHRON ADLDIFF NOREAST MIDWEST WEST AGE ///
  BLACK MALE MARRIED SCHOOL FAMINC EMPLOYED PRIVINS MEDICAID
psum sec6_3_summ OFP $XLIST
poisson OFP $XLIST, vce(robust)
pex sec6_3_poisson
nbreg OFP $XLIST, vce(robust) dispersion(constant)
pnz sec6_3_nb1
psc sec6_3_nb1_ll e(ll)
nbreg OFP $XLIST, vce(robust)
pnz sec6_3_nb2
psc sec6_3_nb2_ll e(ll)
generate DOFP = OFP > 0
logit DOFP $XLIST, vce(robust)
pex sec6_3_hurdle_logit
scalar ll1 = e(ll)
tnbreg OFP $XLIST if OFP>0, dispersion(mean) vce(robust)
pnz sec6_3_hurdle_ztnb
psc sec6_3_hurdle_ll ll1 + e(ll)

* 6.4 Recreational trips
use "$racd/racd06data2rectrips", clear
global XLIST SO SKI I FC3 C1 C3 C4
psum sec6_4_summ TRIPS $XLIST
poisson TRIPS $XLIST
pex sec6_4_poisson
poisson TRIPS $XLIST, vce(robust)
pex sec6_4_poisson_rob
quietly glm TRIPS $XLIST, vce(robust) family(poisson)
psc sec6_4_dispers_p e(dispers_p)
psc sec6_4_dispers e(dispers)
predict double yhat, mu
quietly correlate TRIPS yhat
psc sec6_4_rho2 r(rho)^2
scalar deviance = e(deviance)
scalar pearson = e(deviance_p)
quietly glm TRIPS, vce(robust) family(poisson)
psc sec6_4_pearson_ratio pearson/e(deviance_p)
psc sec6_4_deviance_ratio deviance/e(deviance)
quietly poisson TRIPS $XLIST
predict double muhat, n
generate double ystar = ((TRIPS-muhat)^2-TRIPS)/muhat
regress ystar muhat, noconstant vce(robust)
pex sec6_4_lm_nb2_rob
regress ystar, vce(robust)
pex sec6_4_lm_nb1_rob
quietly poisson TRIPS $XLIST, vce(robust)
foreach y of numlist 0/5 8 11 14 17 62 {
   predict double pp`y', pr(`y')
   predict double cump`y', pr(0,`y')
}
replace pp8 = cump8 - cump5
replace pp11 = cump11 - cump8
replace pp14 = cump14 - cump11
replace pp17 = cump17 - cump14
replace pp62 = cump62 - cump17
pmeans sec6_4_pp_poisson pp0 pp1 pp2 pp3 pp4 pp5 pp8 pp11 pp14 pp17 pp62
* Pearson and Andrews chi-square goodness of fit (cells 0, ..., 5, 6+)
generate ycensored = min(TRIPS, 6)
generate one = 1
predict double pyhat, n
generate double pres = TRIPS - pyhat
foreach var in $XLIST {
  generate double pscore`var' = pres*`var'
}
generate double pfitsum = 0
forvalues i = 0/5 {
   generate dy`i' = ycensored == `i'
   predict double pfit`i', pr(`i')
   generate double mfit`i' = dy`i' - pfit`i'
   quietly replace pfitsum = pfitsum + pfit`i'
}
generate dy6 = ycensored == 6
generate double pfit6 = 1 - pfitsum
generate double mfit6 = dy6 - pfit6
scalar Pearson = 0
forvalues i = 0/6 {
   quietly sum mfit`i'
   scalar diffsquared = r(mean)^2
   quietly sum pfit`i'
   scalar Pearson = Pearson + r(N)*diffsquared/r(mean)
}
psc sec6_4_pearson_gof Pearson
drop mfit6
quietly regress one mfit* pres pscore*, noconstant
psc sec6_4_andrews e(N)*e(r2)
* NB2, NB1, NB2 with quadratic costs
nbreg TRIPS $XLIST, dispersion(mean)
pnz sec6_4_nb2
foreach y of numlist 0/5 8 11 14 17 62 {
   predict double pnb`y', pr(`y')
   predict double cumnb`y', pr(0,`y')
}
replace pnb8 = cumnb8 - cumnb5
replace pnb11 = cumnb11 - cumnb8
replace pnb14 = cumnb14 - cumnb11
replace pnb17 = cumnb17 - cumnb14
replace pnb62 = cumnb62 - cumnb17
pmeans sec6_4_pp_nb2 pnb0 pnb1 pnb2 pnb3 pnb4 pnb5 pnb8 pnb11 pnb14 pnb17 pnb62
nbreg TRIPS $XLIST, vce(robust) dispersion(mean)
pnz sec6_4_nb2_rob
nbreg TRIPS $XLIST, vce(robust) dispersion(constant)
pnz sec6_4_nb1_rob
generate double C1sq = C1*C1
generate double C3sq = C3*C3
generate double C4sq = C4*C4
generate double C1C3 = C1*C3
generate double C1C4 = C1*C4
generate double C3C4 = C3*C4
nbreg TRIPS SO I SKI FC3 C1 C3 C4 C1sq C3sq C4sq C1C3 C1C4 C3C4, vce(robust)
pnz sec6_4_nb2_quad
* Finite mixture of Poissons
* From Stata's default start values fmm stops at a lower local maximum
* (log likelihood -938.807). The authors report -938.66, as does StatsPAI;
* started from StatsPAI's estimates (below, in pnz order) Stata stays there
* (-938.660036), which confirms it is a maximum and gives Stata's standard
* errors at it.
fmm 2, vce(robust) difficult: poisson TRIPS $XLIST
display "default start: " %12.6f e(ll)
matrix b0 = e(b)
local v -2.2983818849270476 0.65515517323321848 0.085961297043655807 0.43768434681861834 0.6306139229855463 -0.00981982582615217 0.002735561346182044 1.5422816811801074 -0.68742243536264802 -0.044238444075160865 0.074042629195550796 -0.02922125160180682 -0.072647016661948255 0.069534823635199541 -0.013731690323119708 -1.7664233537864324 2.4792002230935561
local k = 0
forvalues j = 1/`=colsof(b0)' {
    if (b0[1,`j'] == 0 & el(e(V),`j',`j') == 0) continue
    local ++k
    matrix b0[1,`j'] = `: word `k' of `v''
}
fmm 2, vce(robust) difficult from(b0): poisson TRIPS $XLIST
pnz sec6_4_fmm
psc sec6_4_fmm_ll e(ll)
* Hurdle NB2, ZIP, ZINB
generate DTRIPS = TRIPS > 0
logit DTRIPS $XLIST, vce(robust)
pex sec6_4_hurdle_logit
tnbreg TRIPS $XLIST if TRIPS>0, dispersion(mean) vce(robust)
pnz sec6_4_hurdle_ztnb
* inflate FC3 runs off to -infinity (every FC3 = 1 user takes a trip): left out
zip TRIPS $XLIST, inflate($XLIST) vce(robust)
pnzx sec6_4_zip inflate_FC3
psc sec6_4_zip_ll e(ll)
* the inflation constant runs off to -infinity (no zero inflation): left out
zinb TRIPS $XLIST, inflate(_cons) vce(robust)
pnzx sec6_4_zinb_int inflate__cons
* inflate SO, SKI, FC3 and the constant run off to +-infinity: left out
* (at the default tolerance zinb stops while they still grow, 5e-4 (relative) short in
* the others: continued from its own estimates until nothing changes)
quietly zinb TRIPS $XLIST, inflate($XLIST) vce(robust)
matrix bz = e(b)
zinb TRIPS $XLIST, inflate($XLIST) vce(robust) from(bz) tolerance(1e-10) ltolerance(1e-15) nonrtolerance iterate(300)
pnzx sec6_4_zinb inflate_SO inflate_SKI inflate_FC3 inflate__cons
psc sec6_4_zinb_ll e(ll)
quietly zinb TRIPS $XLIST, inflate($XLIST) forcevuong
psc sec6_4_zinb_vuong e(vuong)

* 6.5 Completed fertility
use "$racd/racd06data3fertilityswiss", clear
quietly nbreg children
forvalues i = 0/12 {
   predict double nbfit`i', pr(`i')
}
pmeans sec6_5_swiss_nbfit nbfit*
use "$racd/racd06data4fertilitybritish", clear
quietly nbreg children
forvalues i = 0/12 {
   predict double nbfit`i', pr(`i')
}
pmeans sec6_5_british_nbfit nbfit*
use "$racd/racd06data3fertilityswiss", clear
poisson children, vce(robust)
pex sec6_5_poisson
nbreg children, vce(robust)
pnz sec6_5_nb
fmm 2, vce(robust): poisson children
psc sec6_5_fmm_ll e(ll)
generate dchild = children > 0
logit dchild, vce(robust)
pex sec6_5_hp_logit
pex sec6_5_hnb_logit
scalar ll1 = e(ll)
tpoisson children if children > 0, vce(robust)
pex sec6_5_hp_tpoisson
psc sec6_5_hp_ll ll1 + e(ll)
* underdispersed: ln(alpha) runs off to -infinity and Stata reports "not
* concave"; the constant is compared, ln(alpha) left out
tnbreg children if children > 0, vce(robust) iterate(50)
pnzx sec6_5_hnb_ztnb /_lnalpha
psc sec6_5_hnb_ll ll1 + e(ll)
zip children, inflate(_cons) vce(robust)
pnz sec6_5_zip
psc sec6_5_zip_ll e(ll)
generate childrange = children
replace childrange = 6 if children >= 6 & !missing(children)
oprobit childrange, vce(robust)
pex sec6_5_oprobit
tabulate education, generate(deduc)
tabulate intlang, generate(dlang)
tabulate religion, generate(drelig)
generate double agesq = age^2
drop deduc1 dlang1 drelig1
global XLIST age agesq deduc* dlang* drelig*
poisson children $XLIST, vce(robust)
pex sec6_5_poisson_x
zip children $XLIST, inflate($XLIST) vce(robust)
pnz sec6_5_zip_x
psc sec6_5_zip_x_ll e(ll)

* 6.6 The three data-generating processes (NumPy draws)
import delimited using "$racd/sim_ch06.csv", clear asdouble
poisson yp x
pex sec6_6_poisson
fmm 2: poisson yfm x
pnz sec6_6_fmm
psc sec6_6_fmm_ll e(ll)
generate dyH = yh > 0
cloglog dyH x
pex sec6_6_binary_poisson
tpoisson yh x if yh > 0
pex sec6_6_ztp

parity_close
