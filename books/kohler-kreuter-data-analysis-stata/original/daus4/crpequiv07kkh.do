// PSID Equivalence file from CNEF
// -------------------------------
// kkstata@web.de
local cnef ~/data/cnef

use `cnef'/pequiv_2007, clear

keep x11101ll x11102 d11104 d11106 d11107 d11109 e11101 e11103  ///
  i11101 i11102 i11110 

foreach var of varlist x11102-i11102 {
	gettoken first: var, parse("_")
	ren `var' `first'07
}

label variable x11101ll "Person identification number"
label variable x1110207	"HH identification number"
label variable d1110407	"Marital status of individual"
label variable d1110607	"Number of persons in hh"
label variable d1110707	"Number of children in hh"
label variable d1110907	"Number of years of education"
label variable e1110107	"Annual work hours of individual"
label variable e1110307	"Employment level of individual"
label variable i1110107	"HH pre-government income"
label variable i1110207	"HH post-government income"
label variable i1111007	"Individual labor earnings"

label define e03 1 "Full time" 2 "Part time" 3 "Not working", modify
label define d04 6 ">18, not with partner" 7 "<18, not with partner", modify


save pequiv07kkh, replace

exit

