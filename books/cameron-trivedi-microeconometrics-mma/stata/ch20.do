* Cameron and Trivedi, Chapter 20 -- count data (mma20p1count.do): Poisson
* and negative binomial models of physician visits, RAND HIE.
clear all
do mma_setup.do
parity_open ch20

use "$mma/randdata.dta", clear
drop if educdec==.
rename mdvis MDU
rename linc LINC
rename lfam LFAM
rename educdec EDUCDEC
rename xage AGE
rename female FEMALE
rename child CHILD
rename fchild FEMCHILD
rename black BLACK
rename disea NDISEASE
rename physlm PHYSLIM
rename hlthg HLTHG
rename hlthf HLTHF
rename hlthp HLTHP
rename idp IDP
rename logc LC
rename lpi LPI
rename fmde FMDE
global XLIST LC IDP LPI FMDE PHYSLIM NDISEASE HLTHG HLTHF HLTHP /*
     */ LINC LFAM EDUCDEC AGE FEMALE CHILD FEMCHILD BLACK

local out
forvalues k = 0/5 {
    quietly count if MDU == `k'
    local out `out' p`k' `: di %21.0g r(N)/_N'
}
quietly summarize MDU
pnum sec20_3_mdu_freq `out' mean r(mean) var r(Var)

poisson MDU $XLIST
pex ex20_3_poisson
estat ic
matrix S = r(S)
pnum ex20_3_poisson_stats ll e(ll) aic S[1,5] bic S[1,6]
poisson MDU $XLIST, robust
pex ex20_3_poisson_robust
poisson MDU $XLIST, cluster(zper)
pex ex20_3_poisson_cluster

nbreg MDU $XLIST
pex ex20_3_nbreg
pnum ex20_3_nbreg_lnalpha ln_alpha _b[/lnalpha] se_ln_alpha _se[/lnalpha]
estat ic
matrix S = r(S)
pnum ex20_3_nbreg_stats ll e(ll) aic S[1,5] bic S[1,6]
nbreg MDU $XLIST, robust
pex ex20_3_nbreg_robust
nbreg MDU $XLIST, cluster(zper)
pex ex20_3_nbreg_cluster

parity_close
