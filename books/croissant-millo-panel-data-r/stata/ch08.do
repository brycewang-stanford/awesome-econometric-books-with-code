* Croissant and Millo, Panel Data Econometrics with R, Chapter 8 (ch08.do).
clear all
do cm_setup.do
parity_open ch08

capture program drop pfirst
program define pfirst
    * pfirst <id> <varlist>: export only the listed terms (and N)
    gettoken id 0 : 0
    foreach v of local 0 {
        file write pfile "`id',`v'," %21.0g (_b[`v']) "," %21.0g (_se[`v']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

* Example 8-1
use "$cm/Reelection.dta", clear
keep if narrow == 1
local X ddefterm ddefey gdppc dev nd maj
logit reelect `X'
pex ex8_1_logit
probit reelect `X'
pex ex8_1_probit
xtset country
xtlogit reelect `X', re intmethod(ghermite) intpoints(20)
pex ex8_1_relogit
xtprobit reelect `X', re intmethod(ghermite) intpoints(20)
pex ex8_1_reprobit

* Example 8-3
use "$cm/MagazinePrices.dta", clear
keep if included == 1
logit change length cuminf cumsales
pex ex8_3_logit
logit change i.magazine length cuminf cumsales
pfirst ex8_3_logit_fe length cuminf cumsales
clogit change length cuminf cumsales, group(id)
pex ex8_3_clogit

* Example 8-5
use "$cm/Donors.dta", clear
gen sgift = treatment == 2
gen lgift = treatment == 3
gen vcm = treatment == 1
gen prc = prcontr == 2
foreach t in vcm sgift lgift {
    gen `t'_prc = `t'*prc
}
xtset id
xtreg donation sgift lgift prc, fe
pex ex8_5_t31
xtreg donation sgift lgift vcm_prc sgift_prc lgift_prc, fe
pex ex8_5_t32
xttobit donation sgift lgift prc, ll(0) intpoints(30)
pex ex8_5_t5a
pnum ex8_5_t5a_sigma sigma_u e(sigma_u) sigma_e e(sigma_e)
xttobit donation sgift lgift vcm_prc sgift_prc lgift_prc, ll(0) intpoints(30)
pex ex8_5_t5b
pnum ex8_5_t5b_sigma sigma_u e(sigma_u) sigma_e e(sigma_e)

* Example 8-6
use "$cm/GiantsShoulders.dta", clear
gen age = year - pubyear
gen brcd = brc == 2
gen window = brc == 2 & abs(brcyear - year) <= 1
gen post_brc = brc == 2 & year - brcyear > 1
replace age = 0 if age == 31
replace year = 1970 if year < 1975
replace year = 1975 if year >= 1975 & year < 1980
gen lcit = ln(1 + citations)
regress lcit i.age brcd window post_brc
pfirst ex8_6_t3c1 brcd window post_brc
regress lcit i.age i.pair i.year brcd window post_brc
pfirst ex8_6_t3c2 brcd window post_brc
xtnbreg citations brcd window post_brc i.age i.year, fe i(pair)
pfirst ex8_6_t3c3 brcd window post_brc
xtnbreg citations window post_brc i.age i.year, fe i(article)
pfirst ex8_6_t3c4 window post_brc
parity_close
