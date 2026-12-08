* Heiss and Brunner, Using Julia for Introductory Econometrics, Chapter 10 --
* Stata reference run (ch10.do).
clear all
do hj_setup.do
parity_open ch10

use "$hd/intdef.dta", clear
regress i3 inf def
pex ex10_2

use "$hd/fertil3.dta", clear
tsset year
regress gfr pe L.pe L2.pe ww2 pill
pex ex10_4
test pe L.pe L2.pe
psc ex10_4_f_pe r(F)
psc ex10_4_f_pe_pval r(p)
lincom pe + L.pe + L2.pe
plc ex10_4_lrp
psc ex10_4_b_pe_tot r(estimate)
generate double ptm1pt = L.pe - pe
generate double ptm2pt = L2.pe - pe
regress gfr pe ptm1pt ptm2pt ww2 pill
pex ex10_4_lrp_reg

use "$hd/hseinv.dta", clear
generate double ln_invpc = log(invpc)
generate double ln_price = log(price)
regress ln_invpc ln_price
pex ex10_7_wot
regress ln_invpc ln_price t
pex ex10_7_wt

use "$hd/barium.dta", clear
foreach v in chnimp chempi gas rtwex {
    generate double ln_`v' = log(`v')
}
regress ln_chnimp ln_chempi ln_gas ln_rtwex befile6 affile6 afdec6 feb mar apr may jun jul aug sep oct nov dec
pex ex10_11

parity_close
