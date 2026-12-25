* Croissant, Microeconometrics with R, Chapter 12 (ch12.do).
clear all
do mx_setup.do
parity_open ch12

* after poisson: mean, variance, share of zeros, predicted share, NB1 overdispersion t
capture program drop pdisp
program define pdisp
    args id y
    tempvar mu v z f
    estimates store _pdisp
    predict double `mu', n
    gen double `v' = ((`y' - `mu')^2 - `y')/`mu'
    gen double `z' = `y' == 0
    gen double `f' = exp(-`mu')
    quietly summarize `y'
    scalar d_mu = r(mean)
    scalar d_om = r(Var)
    quietly summarize `z'
    scalar d_z = r(mean)
    quietly summarize `f'
    scalar d_f = r(mean)
    quietly regress `v'
    pnum `id' mu d_mu omega d_om zero d_z fzero d_f test _b[_cons]/_se[_cons]
    estimates restore _pdisp
end

use "$mx/doctor_aus.dta", clear
gen age2 = age^2
poisson doctorco i.sex age age2 income i.insurance illness actdays hscore i.chcond
pex sec12_1_p_doctor_aus
pdisp sec12_1_disp_doctor_aus doctorco

use "$mx/micsr_count_strikes.dta", clear
poisson strikes output
pex sec12_1_p_strikes
pdisp sec12_1_disp_strikes strikes

use "$mx/bids.dta", clear
gen size2 = size^2
poisson numbids legrest realrest finrest whtknght bidprem insthold size size2 regulation
pex sec12_1_p_bids
pdisp sec12_1_disp_bids numbids

use "$mx/doctor_us.dta", clear
poisson doctvisits age male white school married i.health
pex sec12_1_p_doctor_us
pdisp sec12_1_disp_doctor_us doctvisits

use "$mx/majordrg.dta", clear
keep if cardhldr == 1
poisson majordrg age income expinc avgexp major
pex sec12_1_p_majordrg
pdisp sec12_1_disp_majordrg majordrg

use "$mx/publications.dta", clear
poisson articles i.sex i.marital kids phd mentor
pex sec12_1_p_publications
pdisp sec12_1_disp_publications articles

use "$mx/somerville.dta", clear
poisson visits quality i.ski income i.feesom costcon costsom costhoust
pex sec12_1_p_somerville
pdisp sec12_1_disp_somerville visits

* cigmales (race 1 other 2 white)
use "$mx/micsr_count_cigmales.dta", clear
gen age2 = age^2
gen educ2 = educ^2
gen age3 = age^3
gen educ3 = educ^3
gen educage = educ*age
gen race_white = race == 2
local xc habit price restaurant income age age2 educ educ2 famsize race_white
poisson cigarettes `xc'
pex sec12_1_p_cigmales
pdisp sec12_1_disp_cigmales cigarettes
predict double mu, n
gen double p2 = (cigarettes - mu)^2/mu
quietly summarize p2
scalar phic = r(sum)/(e(N) - e(k))
matrix b = e(b)
matrix V = e(V)*phic
epost b V `e(N)'
pex sec12_4_qpois_cig
local exo price restaurant income age age2 educ educ2 famsize race_white
local ins age3 educ3 educage lagprice reslgth
local T
foreach v in habit `exo' _cons {
    local T `T' `v' `v'
}
* With ivpoisson's default tolerances the estimates stop up to 4e-4 (one-step) and 1.2e-3
* (two-step) from the minimum of the GMM criterion (J = 7.467688 against 7.467314), so
* both are fitted with tight ones. The default runs are:
*   ivpoisson gmm cigarettes `exo' (habit = `ins'), multiplicative onestep
*   ivpoisson gmm cigarettes `exo' (habit = `ins'), multiplicative
local tight conv_ptol(1e-15) conv_vtol(1e-15) conv_maxiter(500)
ivpoisson gmm cigarettes `exo' (habit = `ins'), multiplicative onestep `tight'
pterms sec12_4_iv_cig `T'
ivpoisson gmm cigarettes `exo' (habit = `ins'), multiplicative `tight'
display %12.8f e(J)
pterms sec12_4_gmm_cig `T'

* trips
use "$mx/micsr_count_trips.dta", clear
local X workschl size dist smsa fulltime distnod realinc weekend car
regress trips `X'
pex sec12_2_lm
poisson trips `X'
pex sec12_1_p_trips
pdisp sec12_1_disp_trips trips
scalar ll_pois = e(ll)
local N = e(N)
predict double mu, n
gen double p2 = (trips - mu)^2/mu
quietly summarize p2
scalar phi = r(sum)/(e(N) - e(k))
pnum sec12_2_phi phi phi sqrt_phi sqrt(phi)
matrix b = e(b)
matrix V = e(V)*phi
epost b V `N'
pex sec12_2_qpois
poisson trips `X', vce(robust)
matrix b = e(b)
matrix V = e(V)*(`N'-1)/`N'
epost b V `N'
pex sec12_2_sandwich
gen double r = (trips - mu)^2/mu - trips/mu
regress r
pex sec12_2_areg1
regress r mu, noconstant
pex sec12_2_areg2

nbreg trips `X', dispersion(constant)
pex sec12_3_nb1
scalar d1 = e(delta)
nbreg trips `X'
pex sec12_3_nb2
scalar ll_nb2 = e(ll)
quietly summarize trips
pnum sec12_3_disp nb1 1+d1 nb2 1+e(alpha)*r(mean)

gen pos = trips > 0
* workschl separates the data: at the default tolerance cloglog stops while its
* coefficient still grows, 9e-4 (relative) short in the others
cloglog pos `X', asis tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12) iterate(100)
local T
foreach v in workschl size dist smsa fulltime distnod realinc weekend car _cons {
    if "`v'" != "workschl" local T `T' `v' `v'
}
pterms sec12_3_hurdle_zero `T'
scalar ll_z = e(ll)
local T count_const _cons
foreach v of local X {
    local T `T' count_`v' `v'
}
tpoisson trips `X' if trips > 0, ll(0)
pterms sec12_3_hurdle_count `T'
scalar ll_tp = e(ll)
tnbreg trips `X' if trips > 0, ll(0)
pterms sec12_3_hurdle_nb_count `T' ln_alpha /lnalpha

local Z _cons trips:_cons
foreach v of local X {
    local Z `Z' `v' trips:`v'
}
local Z `Z' inflate_const inflate:_cons
foreach v of local X {
    if "`v'" != "workschl" local Z `Z' inflate_`v' inflate:`v'
}
zip trips `X', inflate(`X')
pterms sec12_3_zip `Z'
scalar ll_zip = e(ll)
zinb trips `X', inflate(`X')
pterms sec12_3_zinb `Z' ln_alpha /lnalpha
pnum sec12_3_aic pois -2*ll_pois+20 nb2 -2*ll_nb2+22 hurdle -2*(ll_z+ll_tp)+40 zip -2*ll_zip+40

* drinks
use "$mx/micsr_count_drinks.dta", clear
poisson drinks advice income i.age educ i.race i.marital i.empstatus i.region
pex sec12_4_kt_pois

parity_close
