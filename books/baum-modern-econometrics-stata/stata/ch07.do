* Baum, IMEUS 2e, Chapter 7 -- regression with indicator variables (author's ch7.do).
* Numbered ex7_1, ex7_2, ... in the order of the do-file. Graphs (marginsplot,
* tsline, twoway) are left out.
clear all
do bm_setup.do
parity_open ch07

use "$im/nedata", clear
mean dpipc, over(state)
pex ex7_1
regress dpipc i.state
pex ex7_2
margins state
pmg ex7_3

use "$wu/nlsw88", clear
keep if !missing(wage + race + union)
generate lwage = log(wage)
psumm ex7_4 wage race union tenure

regress lwage i.race i.union
pex ex7_5
testparm i.race
ptest ex7_5_t
margins race
pmg ex7_6
margins union
pmg ex7_7
contrast union
pnum ex7_8 F el(r(F),1,1) df el(r(df),1,1) p el(r(p),1,1)

margins race, over(union)
pmg ex7_9
margins, at(union=(0 1) race=(1 2 3)) contrast(at(r) nowald)
pmg ex7_10

regress lwage i.race##i.union
pex ex7_11
testparm i.race#i.union
ptest ex7_11_t

regress lwage i.race i.union ttl_exp
pex ex7_12
testparm i.race
ptest ex7_12_t

regress lwage i.race i.union##c.ttl_exp
pex ex7_13
margins, dydx(ttl_exp) over(union) post
pmg ex7_14
contrast union
pnum ex7_14_c F el(r(F),1,1) df el(r(df),1,1) p el(r(p),1,1)

regress lwage i.union i.race##c.ttl_exp
pex ex7_15
testparm i.race#c.ttl_exp
ptest ex7_15_t

regress lwage c.ttl_exp##i.(union race)
pex ex7_16
testparm c.ttl_exp#i.(union race)
ptest ex7_16_t

regress lwage i.union##c.ttl_exp
pex ex7_17
margins union, dydx(ttl_exp)
pmg ex7_18

regress lwage c.ttl_exp if !union
pex ex7_19a
predict double unw if e(sample), residual
regress lwage c.ttl_exp if union
pex ex7_19b
predict double nunw if e(sample), residual
generate double allres = unw
replace allres = nunw if !mi(nunw)
sdtest allres, by(union)
pnum ex7_19 F r(F) sd1 r(sd_1) sd2 r(sd_2) p r(p)

regress lwage union tenure i.union#c.tenure, vce(robust)
pex ex7_20

regress lwage i.union##c.ttl_exp, robust
pex ex7_21
margins, dydx(ttl_exp) over(union)
pmg ex7_22

use "$wu/turksales", clear
tsset
generate qseas = quarter(dofq(t))
summarize sales, meanonly
local mu = r(mean)
regress sales i.qseas
pex ex7_23
predict double salesSA, residual
replace salesSA = salesSA + `mu'
psumm ex7_24 sales salesSA

regress sales i.qseas t
pex ex7_25
testparm i.qseas
ptest ex7_25_t
predict double salesSADT, residual
replace salesSADT = salesSADT + `mu'
psumm ex7_26 salesSADT

use "$wu/nlsw88", clear
generate lwage = log(wage)
generate expcat = irecode(ttl_exp,2,6,12,40)
forvalues k = 0/3 {
    quietly count if expcat == `k'
    pnum ex7_27 share`k' r(N)/_N
}
regress lwage i.expcat##c.ttl_exp
pex ex7_28
margins, eydx(ttl_exp) over(expcat)
pmg ex7_29
predict double lwagehat
psumm ex7_29_hat lwagehat
margins, at(ttl_exp=2 expcat=0) at(ttl_exp=2.01 expcat=1) at(ttl_exp=12 expcat=2) at(ttl_exp=12.01 expcat=3)
pmg ex7_30

sort ttl_exp
makespline linear ttl_exp, local knotslist(2 6 12)
regress lwage _sp*
pex ex7_31
predict double lwagespline
psumm ex7_31_hat lwagespline

capt drop _bsp*
drop lwagespline
makespline bspline ttl_exp, knotslist(2 6 12) replace
regress lwage _bsp*
pex ex7_32
predict double lwagespline
psumm ex7_32_hat lwagespline
regress lwage _bsp_1_1-_bsp_1_6
pex ex7_32_six
drop lwagespline
predict double lwagespline
psumm ex7_32_six_hat lwagespline

use "$wu/usmacro", clear
generate fedpol = tin(1979q4,1982q1)
regress inflation c.(ogap fedfunds)##i.fedpol
pex ex7_33
testparm 1.fedpol c.ogap#1.fedpol c.fedfunds#1.fedpol
ptest ex7_33_t

regress inflation ogap fedfunds
pex ex7_34
estat sbknown, break(tq(1979q4) tq(1982q1))
ptest ex7_34_sb chi2

parity_close
