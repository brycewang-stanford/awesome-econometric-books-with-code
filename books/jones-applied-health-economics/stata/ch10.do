* Jones, Rice, Bago d'Uva and Balia, Applied Health Economics (2nd ed.), Chapter 10
* (original/AHE_2ed_Ch_10.do): non-response and attrition in the BHPS.
clear all
do ahe_setup.do
parity_open ch10
do ah_panel_setup.do 10

* attrition table (the book's program "table")
gen miss = insampm
replace miss = . if insampm == 0
quietly summ miss if wavenum == 1
scalar N0 = r(N)
forvalues j = 2/8 {
    quietly summ miss if (wavenum == `j'-1)
    scalar N1 = r(N)
    quietly summ miss if (wavenum == `j' & miss[_n-1] ~= .)
    scalar N2 = r(N)
    quietly summ miss if (wavenum == `j' & miss[_n-1] == .)
    scalar N3 = r(N)
    quietly summ miss if (wavenum == `j')
    scalar N4 = r(N)
    pnum sec10_1_attrition N1_`j' N1 N4_`j' N4 surv_`j' N4/N0 dropout_`j' N1-N2 rejoiner_`j' N3 rattr_`j' (N1-N2)/N1 nattr_`j' (N1-N4)/N1
}

* Verbeek-Nijman variable-addition tests (the random-effects versions are not compared:
* sp.panel_probit is too slow on this panel; see the book README)
quietly probit y $xvard Ti, robust cluster(pid)
test Ti = 0
psc sec10_2_ti_pooled r(chi2)
* quietly xtprobit y $xvars Ti, intp(24)
* test Ti = 0
* psc sec10_2_ti_re r(chi2)
quietly probit y $xvars allwavesm, robust cluster(pid)
test allwavesm = 0
psc sec10_2_all_pooled r(chi2)
* quietly xtprobit y $xvars allwavesm, intp(24)
* test allwavesm = 0
* psc sec10_2_all_re r(chi2)
quietly probit y $xvars nextwavem, robust cluster(pid)
test nextwavem = 0
psc sec10_2_next_pooled r(chi2)
* quietly xtprobit y $xvars nextwavem, intp(24)
* test nextwavem = 0
* psc sec10_2_next_re r(chi2)

quietly probit y $xvarw Ti, robust cluster(pid)
test Ti = 0
psc sec10_2_ti_pooled_w r(chi2)
* quietly xtprobit y $xvarw Ti, intp(24)
* test Ti = 0
* psc sec10_2_ti_re_w r(chi2)
quietly probit y $xvarw allwavesm, robust cluster(pid)
test allwavesm = 0
psc sec10_2_all_pooled_w r(chi2)
* quietly xtprobit y $xvarw allwavesm, intp(24)
* test allwavesm = 0
* psc sec10_2_all_re_w r(chi2)
quietly probit y $xvarw nextwavem, robust cluster(pid)
test nextwavem = 0
psc sec10_2_next_pooled_w r(chi2)
* quietly xtprobit y $xvarw nextwavem, intp(24)
* test nextwavem = 0
* psc sec10_2_next_re_w r(chi2)

* inverse-probability weights from wave-by-wave response probits
forvalues j = 2/8 {
    probit insampm $z1 if (wavenum == `j')
    pex sec10_3_resp`j'
    predict p`j', p
    gen ipw`j' = 1/p`j'
}
gen ipw = 1
forvalues k = 2/8 {
    replace ipw = ipw`k' if wavenum == `k'
}
drop p2-ipw8
quietly summ ipw
pnum sec10_3_ipw mean r(mean) sd r(sd) N r(N) min r(min) max r(max)

probit y $xvarw [pweight=ipw], robust cluster(pid)
pex sec10_3_ipw_probit
quietly probit y $xvarw_f [pweight=ipw], robust cluster(pid)
margins, dydx(*) post
pex sec10_3_ipw_ape

global xvarw "hprobt_1 male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite lninc prof mantech skillmn ptskill unskill hprobt1 mlninc"
global xvarw_f "i.hprobt_1 i.male i.widowed i.nvrmar i.divsep i.deghdeg i.hndalev i.ocse hhsize nch04 nch511 nch1218 c.age c.age#c.age c.age#c.age#c.age i.nonwhite lninc i.prof i.mantech i.skillmn i.ptskill i.unskill i.hprobt1 mlninc"
probit y $xvarw [pweight=ipw] if allwavesm==1, robust cluster(pid)
pex sec10_3_ipw_bal
quietly probit y $xvarw_f [pweight=ipw] if allwavesm==1, robust cluster(pid)
margins, dydx(*) post
pex sec10_3_ipw_bal_ape

parity_close
