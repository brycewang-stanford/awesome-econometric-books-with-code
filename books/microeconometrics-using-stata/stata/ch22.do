* Microeconometrics Using Stata (2nd ed.), Chapter 22: nonlinear panel-data
* models -- Stata reference run of mus222pannonlin.do. logitfe, xtheckman and
* graphs are left out.
clear all
do mus_setup.do
parity_open ch22

use "$mus/mus218rhie", clear
xtset id year
psum sec22_3_summ dmdu med mdu lcoins ndisease female age lfam child
pwcorr dmdu l.dmdu
qui correlate dmdu l.dmdu
psc sec22_3_corr1 r(rho)
global x lcoins ndisease female age lfam child

* 22.4  Binary outcome
logit dmdu $x, vce(cluster id) nolog
pex sec22_4_logit
xtlogit dmdu $x, pa corr(exch) vce(robust) nolog
pex sec22_4_pa
* tight tolerances: at the default ones the coefficients stop 2e-6 short
xtlogit dmdu $x, re nolog vce(robust) tolerance(1e-10) nrtolerance(1e-12)
pex sec22_4_re, eq(dmdu)
xtlogit dmdu $x, fe nolog
pex sec22_4_fe
bysort id: egen double aveage = mean(age)
by id: egen double avelfam = mean(lfam)
by id: egen double avechild = mean(child)
xtlogit dmdu $x aveage avelfam avechild, re vce(robust) nolog tolerance(1e-10) nrtolerance(1e-12)
pex sec22_4_cre, eq(dmdu)
qui xtlogit dmdu $x, pa corr(exch)
margins, dydx(*)
pmg sec22_4_me_pa

* 22.5  Ordered outcome: random-effects ordered logit
recode mdu (0 = 1) (1/2 = 2) (3/4 = 3) (5/6 = 4) (7/8 = 5) (8/12 = 6) (13/999 = 7), gen(cmdu)
xtologit cmdu $x, nolog          // sp.meologit has no robust vce
pkeep sec22_5_ologit lcoins ndisease female age lfam child cut1:_cons cut2:_cons cut3:_cons cut4:_cons cut5:_cons cut6:_cons
psc sec22_5_sigma2 _b[sigma2_u:_cons]

* 22.6  Tobit for visits
xttobit med $x, ll(0) nolog
pnz sec22_6_xttobit_scaled

* 22.8  Counts
poisson mdu $x, vce(cluster id)
pex sec22_8_poisson
xtpoisson mdu $x, pa corr(unstr) vce(robust)
pex sec22_8_pa
xtpoisson mdu $x, re nolog
pnz sec22_8_re_gamma
xtpoisson mdu $x, re normal nolog          // sp.meglm has no robust vce
pex sec22_8_re_normal, eq(mdu)
psc sec22_8_sigma2 exp(_b[/lnsig2u])
xtpoisson mdu $x, fe vce(robust)
pex sec22_8_fe_rob
xtpoisson mdu $x, fe nolog
pex sec22_8_fe
xtpoisson mdu $x, pa corr(exch) vce(robust)
pex sec22_8_pa_exch
xtnbreg mdu $x, pa corr(exch) vce(robust)
pex sec22_8_nbpa
xtnbreg mdu $x, re
pnz sec22_8_nbre

* 22.9  Quantile regression for panels: the PSID wages
use "$mus/mus208psid", clear
qreg2 lwage exp exp2 wks ed, quant(.25) cluster(id)
pex sec22_9_q25_cl
qreg2 lwage exp exp2 wks ed, quant(.25)
pex sec22_9_q25
qreg2 lwage exp exp2 wks ed, quant(.75) cluster(id)
pex sec22_9_q75_cl
qreg2 lwage exp exp2 wks ed, quant(.75)
pex sec22_9_q75
qui regress lwage exp exp2 wks ed
predict double residuals_i, resid
sort id
by id: egen double alphahat_i = mean(residuals_i)
psum sec22_9_alphahat alphahat_i

parity_close
