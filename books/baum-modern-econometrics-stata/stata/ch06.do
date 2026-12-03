* Baum, IMEUS 2e, Chapter 6 -- regression with non-i.i.d. errors (author's ch6.do).
* Numbered ex6_1, ex6_2, ... in the order of the do-file. Graphs (ac) and the
* etable displays are left out.
* Stata 19 commands of the do-file that Stata 18 does not have:
*   regress ..., vce(hc3 children)      -- not run (no Stata 18 equivalent)
*   regress D.rs LD.r20, vce(hac bartlett 5) -- newey D.rs LD.r20, lag(5)
clear all
do bm_setup.do
parity_open ch06

use "$im/fertil2", clear
quietly regress ceb age agefbrth contracept
pex ex6_1
psumm ex6_1_sum ceb age agefbrth contracept children if e(sample)
regress ceb age agefbrth contracept, vce(robust)
pex ex6_2
quietly regress ceb age agefbrth contracept, vce(hc2)
pex ex6_3
quietly regress ceb age agefbrth contracept, vce(hc3)
pex ex6_4

regress ceb age agefbrth contracept, vce(cluster children)
pex ex6_5
quietly regress ceb age agefbrth contracept, vce(hc2 children)
pex ex6_6

regress ceb age agefbrth contracept, vce(cluster children educ)
pex ex6_7
correlate children educ if e(sample)
psc ex6_7_corr r(rho)

use "$im/ukrates", clear
tsset
psumm ex6_8 rs r20
quietly regress D.rs LD.r20
pex ex6_9
newey D.rs LD.r20, lag(5)
pex ex6_10

use "$im/hprice2a", clear
regress lprice rooms crime ldist
pex ex6_11
estat hettest, iid
pnum ex6_11_bp stat r(chi2) df r(df) p r(p)
estat hettest rooms crime ldist, iid
pnum ex6_11_bp3 stat r(chi2) df r(df) p r(p)
whitetst
pnum ex6_11_white stat r(white) df r(df) p r(p)
regress lprice rooms crime ldist [aw=1/(c.rooms#c.rooms)]
pex ex6_12

use "$im/nedata", clear
psumm ex6_13 dpipc
regress dpipc year
pex ex6_14
predict double eps, residual
robvar eps, by(state)
pnum ex6_14_robvar w0 r(w0) df1 r(df_1) df2 r(df_2) w50 r(w50) w10 r(w10)
by state, sort: egen sd_eps = sd(eps)
generate double gw_wt = 1/sd_eps^2
quietly levelsof state, local(states)
local j = 0
foreach s of local states {
    local ++j
    quietly summarize sd_eps if state == `s'
    pnum ex6_15 sd`j' r(mean)
}
regress dpipc year [aw=gw_wt]
pex ex6_16

use "$im/pubschl", clear
psumm ex6_17 read_scr expn_stu comp_stu meal_pct enrl_tot
regress read_scr expn_stu comp_stu meal_pct
pex ex6_18
regress read_scr expn_stu comp_stu meal_pct [aw=enrl_tot]
pex ex6_19

use "$im/ukrates", clear
tsset
regress D.rs LD.r20
predict double eps, residual
estat bgodfrey, lags(6)
matrix C = r(chi2)
matrix P = r(p)
pnum ex6_20_bg stat C[1,1] p P[1,1]
wntestq eps
pnum ex6_20_q stat r(stat) df r(df) p r(p)
prais D.rs LD.r20, nolog
pex ex6_21
pnum ex6_21_rho rho_ar1 e(rho) dw0 e(dw_0) dw e(dw)

parity_close
