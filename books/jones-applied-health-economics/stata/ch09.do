* Jones, Rice, Bago d'Uva and Balia, Applied Health Economics (2nd ed.), Chapter 9
* (original/AHE_2ed_Ch_9.do): static and dynamic panel probits of health limitations.
clear all
do ahe_setup.do
parity_open ch09
do ah_panel_setup.do 9

psumm sec9_1_summ y $xvars
psumm sec9_1_summ_bal y $xvars if allwavesm == 1
quietly count if insampm == 1
pnum sec9_1_counts insampm r(N)
quietly count if allwavesm == 1
pnum sec9_1_counts allwavesm r(N)
quietly count if nextwavem < .
pnum sec9_1_counts nextwavem r(N)

global xvarm "$xvars mlninc"
global xvarm_f "$xvars_f mlninc"

* pooled probits, cluster-robust; average partial effects
probit y $xvars, robust cluster(pid)
pex sec9_2_pooled
quietly probit y $xvars_f, robust cluster(pid)
margins, dydx(*) post
pex sec9_2_pooled_ape
probit y $xvars if allwavesm==1, robust cluster(pid)
pex sec9_2_pooled_bal
global xvars_fb "i.male i.widowed i.nvrmar i.divsep i.deghdeg i.hndalev i.ocse hhsize nch04 nch511 nch1218 c.age c.age#c.age c.age#c.age#c.age i.nonwhite lninc i.prof i.mantech i.skillmn i.ptskill i.unskill"
quietly probit y $xvars_fb if allwavesm==1, robust cluster(pid)
margins, dydx(*) post
pex sec9_2_pooled_bal_ape

* Mundlak
probit y $xvarm, robust cluster(pid)
pex sec9_2_mundlak
quietly probit y $xvarm_f, robust cluster(pid)
margins, dydx(*) post
pex sec9_2_mundlak_ape
probit y $xvarm if allwavesm==1, robust cluster(pid)
pex sec9_2_mundlak_bal

* random-effects probits; preaux <id>: log likelihood and /lnsig2u
capture program drop preaux
program define preaux
    args id
    pnum `id'_aux ll e(ll) lnsig2u _b[/lnsig2u] lnsig2u_se _se[/lnsig2u]
end
xtprobit y $xvars_f
pex sec9_2_re12
preaux sec9_2_re12
margins, dydx(*) predict(pu0) post
pex sec9_2_re12_ape
xtprobit y $xvars if allwavesm==1, intp(24)
pex sec9_2_re_bal
preaux sec9_2_re_bal
xtprobit y $xvars if allwavesm==1, intp(24) intmethod(ghermite)
pex sec9_2_re_bal_gh
preaux sec9_2_re_bal_gh
xtprobit y $xvarm, intp(24)
pex sec9_2_re_mundlak
preaux sec9_2_re_mundlak
xtprobit y $xvarm if allwavesm==1, intp(24)
pex sec9_2_re_mundlak_bal
preaux sec9_2_re_mundlak_bal

* conditional (fixed effects) logit
* the coefficient of armed is not identified: in the people whose limitation changes,
* armed = 1 only with y = 0, so it runs off to minus infinity (these runs stop near -18
* with a standard error above 8,000). pexnot exports every other coefficient, and the log
* likelihood is compared too
capture program drop pexnot
program define pexnot
    args id skip
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        if "`nm'" == "`skip'" | `V'[`j', `j'] == 0 continue
        file write pfile "`id',`nm'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
local tight tolerance(1e-10) ltolerance(1e-13) nrtolerance(1e-10)
clogit y $xvars, group(pid) `tight'
pexnot sec9_2_clogit armed
psc sec9_2_clogit_ll e(ll)
clogit y $xvars if allwavesm==1, group(pid) `tight'
pexnot sec9_2_clogit_bal armed
psc sec9_2_clogit_bal_ll e(ll)

* dynamic models
probit y $xvard, robust cluster(pid)
pex sec9_3_dyn
quietly probit y $xvard_f, robust cluster(pid)
margins, dydx(*) post
pex sec9_3_dyn_ape
probit y $xvard if allwavesm==1, robust cluster(pid)
pex sec9_3_dyn_bal
probit y $xvarw, robust cluster(pid)
pex sec9_3_wool
quietly probit y $xvarw_f, robust cluster(pid)
margins, dydx(*) post
pex sec9_3_wool_ape
probit y $xvarw if allwavesm==1, robust cluster(pid)
pex sec9_3_wool_bal

* dynamic random-effects probits
xtprobit y $xvard, intp(24)
pex sec9_3_re_dyn
preaux sec9_3_re_dyn
xtprobit y $xvard if allwavesm==1, intp(24)
pex sec9_3_re_dyn_bal
preaux sec9_3_re_dyn_bal
xtprobit y $xvarw_f, intp(24)
pex sec9_3_re_wool
preaux sec9_3_re_wool
margins, dydx(*) predict(pu0) post
pex sec9_3_re_wool_ape
xtprobit y $xvarw if allwavesm==1, intp(24)
pex sec9_3_re_wool_bal
preaux sec9_3_re_wool_bal

parity_close
