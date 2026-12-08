* Murnane and Willett, Methods Matter, Chapter 8 (UCLA's page: original/stata/ch08.txt).
clear all
do mw_setup.do
parity_open ch08

use "$dd/ch8_dynarski.dta", clear
svyset [pw=wt88], psu(hhid)
svy: mean coll
pex ex8_1
svy: mean coll, over(fatherdec offer)
pex ex8_2
* svy with an if condition: the design is built on the subsample (172 PSUs)
svy if fatherdec == 1: regress coll offer
pex ex8_3_f1
svy if fatherdec == 0: regress coll offer
pex ex8_3_f0
gen offerxfatherdec = offer*fatherdec
svy: regress coll offer fatherdec offerxfatherdec
pex ex8_4
lincom offer + offerxfatherdec
plc ex8_4_lincom
* the same combination as one coefficient of an equivalent model
gen offer_nf = offer*(1-fatherdec)
svy: regress coll offer_nf fatherdec offerxfatherdec
pex ex8_4_reparam

parity_close
