* Chapter 12 -- Nominal responses and discrete choice (travel mode, yogurt brands)
* Reference run for ch12_nominal_responses.py; after the book's ch12.do.
do rh_setup
parity_open ch12
use "$ml/travel1", clear

* 12.2 Multinomial logit
mlogit alt Hinc Psize, baseoutcome(4)
local eqs : coleq e(b)
local eqs : list uniq eqs
forvalues j = 1/3 {
    local e : word `j' of `eqs'
    pex sec12_2_mlogit_`j', eq(`e')
}
pnum sec12_2_mlogit_ll ll e(ll)

* 12.3 Conditional logit with alternative-specific covariates
use "$ml/travel2", clear
clogit Choice GC Ttime, group(traveler)
pex sec12_3_clogit
pnum sec12_3_clogit_ll ll e(ll)
forvalues j = 1/3 {
    generate a`j' = alt==`j'
    generate a`j'_hinc = a`j'*Hinc
    generate a`j'_psize = a`j'*Psize
}
clogit Choice a1 a2 a3 a1_hinc a2_hinc a3_hinc a1_psize a2_psize a3_psize GC Ttime, group(traveler)
pex sec12_3_clogit_casevars

* 12.4 Yogurt brands
use "$ml/yogurt", clear
recode brand (4=3)
egen set = group(house occ)
generate pricec = price*100
generate b1 = brand==1
generate b3 = brand==3
clogit choice b1 b3 feature pricec, group(set) vce(cluster house)
pex sec12_4_clogit

parity_close
