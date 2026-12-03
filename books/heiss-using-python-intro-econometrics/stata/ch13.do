* Heiss and Brunner, Using Python for Introductory Econometrics, Chapter 13 --
* Stata reference run (ch13.do).
clear all
do hp_setup.do
parity_open ch13

use "$hd/cps78_85.dta", clear
generate double expersq100 = exper^2/100
regress lwage i.y85##c.(educ female) exper expersq100 union
pex ex13_2

use "$hd/kielmc.dta", clear
regress rprice nearinc if year == 1978
pex ex13_3_78
regress rprice nearinc if year == 1981
pex ex13_3_81
regress rprice i.year##i.nearinc
pex ex13_3_joint
generate double ln_rprice = log(rprice)
regress ln_rprice i.year##i.nearinc
pex ex13_3_did
generate double agesq_d = age^2
generate double ln_intst = log(intst)
generate double ln_land = log(land)
generate double ln_area = log(area)
regress ln_rprice i.year##i.nearinc age agesq_d ln_intst ln_land ln_area rooms baths
pex ex13_3_didC

use "$hd/crime2.dta", clear
generate id = ceil(_n/2)
generate t = (year == 87)
xtset id year, delta(5)
regress D.crmrte D.unem
pex sec13_1_fd_manual
regress D.crmrte D.t D.unem, noconstant
pex sec13_1_fd

use "$hd/crime4.dta", clear
xtset county year
generate double ln_crmrte = log(crmrte)
regress D.(ln_crmrte year d83 d84 d85 d86 d87 lprbarr lprbconv lprbpris lavgsen lpolpc), noconstant
pex ex13_9

parity_close
