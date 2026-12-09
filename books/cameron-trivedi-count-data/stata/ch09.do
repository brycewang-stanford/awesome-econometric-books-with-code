* Regression Analysis of Count Data (2nd ed.), Chapter 9 -- Stata reference
* run of racd09.do. Left out: xtgee family(nbinomial a), the bootstrap and
* jackknife standard errors (xtpoisson, re is run with its default ones),
* and xtdescribe.
clear all
do racd_setup.do
parity_open ch09

use "$racd/racd09data", clear
tsset id YEAR
global XLIST LOGR LOGR1 LOGR2 LOGR3 LOGR4 LOGR5 LOGK SCISECT dyear2 dyear3 dyear4 dyear5
global XLISTTIMEVARYING LOGR LOGR1 LOGR2 LOGR3 LOGR4 LOGR5 dyear2 dyear3 dyear4 dyear5
pxtsum sec9_3_xtsum PAT LOGR LOGR5 dyear2 dyear5 LOGK SCISECT
local SUM LOGR + LOGR1 + LOGR2 + LOGR3 + LOGR4 + LOGR5

* 9.4 pooled
poisson PAT $XLIST
pex sec9_4_pcs
poisson PAT $XLIST, vce(robust)
pex sec9_4_pcs_rob
poisson PAT $XLIST, vce(cluster id)
pex sec9_4_pcs_clu
lincom `SUM'
plc sec9_4_pcs_clu_sum
nbreg PAT $XLIST
pnz sec9_4_nbcs
psc sec9_4_nb_alpha e(alpha)
nbreg PAT $XLIST, vce(robust)
pnz sec9_4_nbcs_rob
nbreg PAT $XLIST, vce(cluster id)
pnz sec9_4_nbcs_clu
lincom `SUM'
plc sec9_4_nbcs_clu_sum

* 9.4 GEE
xtgee PAT $XLIST, family(poisson) corr(exch)
pex sec9_4_gee_exch
xtgee PAT $XLIST, family(poisson) corr(exch) vce(robust)
pex sec9_4_gee_exch_rob
lincom `SUM'
plc sec9_4_gee_exch_rob_sum
xtgee PAT $XLIST, family(poisson) corr(ar1) vce(robust)
pex sec9_4_gee_ar1_rob

* 9.4 fixed effects
xtpoisson PAT $XLIST, fe
pex sec9_4_pfe
lincom `SUM'
plc sec9_4_pfe_sum
xtpoisson PAT $XLIST, fe vce(robust)
pex sec9_4_pfe_rob
xtnbreg PAT $XLIST, fe
pex sec9_4_nbfe
lincom `SUM'
plc sec9_4_nbfe_sum

* 9.5 random effects
xtpoisson PAT $XLIST, re normal
pex sec9_5_pren
psc sec9_5_pren_ll e(ll)
xtnbreg PAT $XLIST, re
pex sec9_5_nbre
psc sec9_5_nbre_lnr _b[/ln_r]
psc sec9_5_nbre_lns _b[/ln_s]
lincom `SUM'
plc sec9_5_nbre_sum
xtpoisson PAT $XLIST, re
pex sec9_5_pgre
psc sec9_5_pgre_ll e(ll)
psc sec9_5_pgre_lnalpha _b[/lnalpha]
lincom `SUM'
plc sec9_5_pgre_sum
* conditionally correlated random effects: firm means of the R&D terms
preserve
sort id
foreach v in LOGR LOGR1 LOGR2 LOGR3 LOGR4 LOGR5 {
    by id: egen double `v'MEAN = mean(`v')
}
sort id YEAR
xtpoisson PAT $XLIST LOGRMEAN LOGR1MEAN LOGR2MEAN LOGR3MEAN LOGR4MEAN LOGR5MEAN, re
pex sec9_5_pccre
lincom `SUM'
plc sec9_5_pccre_sum
restore

* 9.8 dynamic models
global XLISTD PAT1 LOGR LOGR1 LOGR2 LOGK SCISECT dyear2 dyear3 dyear4 dyear5
poisson PAT $XLISTD, vce(cluster id)
pex sec9_8_dpcs
lincom LOGR + LOGR1 + LOGR2
plc sec9_8_dpcs_sum
xtpoisson PAT $XLISTD, pa vce(robust)
pex sec9_8_dppa
lincom LOGR + LOGR1 + LOGR2
plc sec9_8_dppa_sum
xtpoisson PAT $XLISTD, re
pex sec9_8_dpre
lincom LOGR + LOGR1 + LOGR2
plc sec9_8_dpre_sum
sort id
foreach v in LOGR LOGR1 LOGR2 {
    by id: egen double `v'MEAN = mean(`v')
}
generate PAT_YEAR0 = PAT1 if YEAR==1
bysort id: egen double PAT_INITIAL = mean(PAT_YEAR0)
sort id YEAR
global XLISTD2 PAT1 LOGR LOGR1 LOGR2 LOGK SCISECT PAT_INITIAL LOGRMEAN LOGR1MEAN LOGR2MEAN dyear2 dyear3 dyear4 dyear5
poisson PAT $XLISTD2, vce(cluster id)
pex sec9_8_dpcs2
xtpoisson PAT $XLISTD2, pa vce(robust)
pex sec9_8_dppa2
xtpoisson PAT $XLISTD2, re
pex sec9_8_dpccre
lincom LOGR + LOGR1 + LOGR2
plc sec9_8_dpccre_sum

* Chamberlain GMM
program gmm_poipre
   version 11
   syntax varlist if, at(name) myrhs(varlist) ///
   mylhs(varlist) myidvar(varlist)
   quietly {
   tempvar mu
   gen double `mu' = 0 `if'
   local j = 1
   foreach var of varlist `myrhs' {
      replace `mu' = `mu' + `var'*`at'[1,`j'] `if'
      local j = `j' + 1
      }
   replace `mu' = exp(`mu')
   replace `varlist' = L.`mylhs' - L.`mu'*`mylhs'/`mu' `if'
   }
end
global XLISTTV PAT1 LOGR LOGR1 LOGR2 dyear3 dyear4 dyear5
global IVLISTTV PAT2 LOGR1 LOGR2 LOGR3 dyear3 dyear4 dyear5
global IVLISTTV2 PAT2 PAT3 PAT4 LOGR1 LOGR2 LOGR3 dyear3 dyear4 dyear5
gmm gmm_poipre, mylhs(PAT) myrhs($XLISTTV) myidvar(id) nequations(1) ///
   parameters($XLISTTV) instruments($IVLISTTV, noconstant) onestep vce(cluster id)
pall sec9_8_gmm
gmm gmm_poipre, mylhs(PAT) myrhs($XLISTTV) myidvar(id) nequations(1) ///
  parameters($XLISTTV) instruments($IVLISTTV2, noconstant) twostep vce(cluster id) ///
  conv_ptol(1e-10) conv_vtol(1e-12)
pall sec9_8_gmm_oid
lincom _b[LOGR:_cons]+_b[LOGR1:_cons]+_b[LOGR2:_cons]
plc sec9_8_gmm_oid_sum
estat overid
psc sec9_8_gmm_oid_j r(J)
program gmm_poi2
   version 11
   syntax varlist if, at(name) myrhs(varlist) ///
   mylhs(varlist) myidvar(varlist)
   quietly {
   tempvar mu mubar ybar
   gen double `mu' = 0 `if'
   local j = 1
   foreach var of varlist `myrhs' {
      replace `mu' = `mu' + `var'*`at'[1,`j'] `if'
      local j = `j' + 1
      }
   replace `mu' = exp(`mu')
   egen double `mubar' = mean(`mu') `if', by(`myidvar')
   egen double `ybar' = mean(`mylhs') `if', by(`myidvar')
   replace `varlist' = `mylhs' - `mu'*`ybar'/`mubar' `if'
   }
end
gmm gmm_poi2, mylhs(PAT) myrhs($XLISTTIMEVARYING)          ///
 myidvar(id) nequations(1) parameters($XLISTTIMEVARYING)   ///
 instruments($XLISTTIMEVARYING, noconstant) onestep vce(cluster id)
pall sec9_8_pfe_gmm

parity_close
