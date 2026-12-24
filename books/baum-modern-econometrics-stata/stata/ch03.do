* Baum, IMEUS 2e, Chapter 3 -- organizing and handling economic data
* (author's ch3.do). Numbered ex3_1, ex3_2, ... in the order of the do-file.
* Listings, graphs, describe, labels and collect styling are not exported.
* dtable's tests are the regress F tests it reports ("using test regress"),
* written out here with regress and testparm. Uses tsspell and mvcorr (SSC).
clear all
do bm_setup.do
parity_open ch03

use "$im/parent", clear
joinby family_id using "$im/child"
sort family_id parent_id child_id
pnum ex3_1 N _N
quietly summarize x1
pnum ex3_1 mean_x1 r(mean)
quietly summarize x2
file write pfile "ex3_1,sum_x2," %21.0g (r(sum)) ",0" _n
use "$im/parent", clear
* The book types `bysort family_id:`, which leaves the order of the two parents
* of a family to chance; (parent_id) fixes it
bysort family_id (parent_id): generate partner_id = parent_id[1] if _n == 2
drop if mi(partner_id)
joinby family_id using "$im/child"
pnum ex3_2 N _N
psumm ex3_2b x1 x2 x3

use "$im/mathpnl_wide", clear
preserve
stack expp1992 avgsal1992 expp1998 avgsal1998, into(expp sal) wide clear
psumm ex3_3 expp sal expp1992 expp1998
restore

use "$im/mathpnl_long", clear
separate expp, by(year) veryshortlabel
psumm ex3_4 expp1992 expp1993 expp1994 expp1995 expp1996 expp1997 expp1998

use "$wu/grunfeld", clear
tsset
psumm ex3_5 mvalue invest kstock
collapse (mean) mvalue (sum) totinvYr=invest (mean) kstock, by(year)
psumm ex3_6 mvalue totinvYr kstock

use "$im/grunfeldgaps", clear
xtset company year
xtdescribe
tsspell year, cond(D.year == 1)
egen nspell = max(_spell), by(company)
drop if nspell > 1
xtdescribe
pnum ex3_7 N _N
levelsof company
pnum ex3_7 ncomp r(r)

use "$im/grunfeldgaps", clear
xtset company year
tsspell year, cond(D.year == 1)
replace _spell = F._spell if _spell == 0
egen maxspell = max(_seq + 1), by(company _spell)
drop if maxspell < 5
xtdescribe
pnum ex3_8 N _N
psumm ex3_8b invest mvalue kstock

use "$wu/grunfeld", clear
recode year (1935/1939=1) (1040/1944=2) (1945/1949=3) (1950/1954=4), generate(quinq)
statsby mean=r(mean) sd=r(sd), by(quinq) saving("`c(tmpdir)'/quinq", replace): summarize invest
use "`c(tmpdir)'/quinq", clear
list, noobs
sort quinq
foreach v in quinq mean sd {
    mkmat `v', matrix(T)
    pmat ex3_9_`v' T
}

use "$wu/grunfeld", clear
drop if company > 4
xtset company year
mvcorr invest mvalue, window(5) generate(rho)
sort company year
mkmat rho if !mi(rho), matrix(T)
pmat ex3_10 T
count if !mi(rho)
pnum ex3_10_n n r(N)

use "$im/reshapestate", clear
reshape long pop, i(state) j(year)
psumm ex3_11 pop year area
reshape wide pop, i(state) j(year)
psumm ex3_12 pop1970 pop1980 pop1990 pop2000

frames reset
use "$im/pulse_week52", clear
psumm ex3_13 hhincome
frame create pop
frame pop: use "$im/pop2020_2023", clear
frame create election2020
frame election2020: use "$im/votes20", clear
frame create medinc_R
frame medinc_R: use "$im/medinc", clear
frame medinc_R: drop if mi(rcat)
frame create medinc_A
frame medinc_A: use "$im/medinc", clear
frame medinc_A: drop if mi(acat)
frame create medinc_E
frame medinc_E: use "$im/medinc", clear
frame medinc_E: drop if mi(ecat)
frlink m:1 STATE, frame(election2020)
frget d_share, from(election2020)
frlink m:1 STATE, frame(pop)
frget lpop2022 drate2022, from(pop)
frlink m:1 rcat, frame(medinc_R)
frget medinc_r medinc_del_r RACE, from(medinc_R)
frlink m:1 acat, frame(medinc_A)
frget medinc_a medinc_del_a arange, from(medinc_A)
frlink m:1 ecat, frame(medinc_E)
frget medinc_e medinc_del_e educ, from(medinc_E)

* tabstat hhincome medinc_x if !mi(hhincome), by(category) nototal
local k = 0
foreach c in r a e {
    local ++k
    local cat = cond("`c'" == "r", "rcat", cond("`c'" == "a", "acat", "ecat"))
    levelsof `cat' if !mi(hhincome), local(levels)
    foreach l of local levels {
        quietly summarize hhincome if `cat' == `l' & !mi(hhincome)
        file write pfile "ex3_14_`c',hh`l'," %21.0g (r(mean)) ",0" _n
        quietly summarize medinc_`c' if `cat' == `l' & !mi(hhincome)
        file write pfile "ex3_14_`c',med`l'," %21.0g (r(mean)) ",0" _n
    }
}

regress hhincome d_share lpop2022 drate2022 medinc_r medinc_del_r, vce(cluster STATE)
pex ex3_15
regress hhincome d_share lpop2022 drate2022 medinc_a medinc_del_a, vce(cluster STATE)
pex ex3_16
regress hhincome d_share lpop2022 drate2022 medinc_e medinc_del_e, vce(cluster STATE)
pex ex3_17

generate cregion = frval(pop,cregion)
tabulate cregion, matcell(F)
pmat ex3_18 F
fralias add census_division = cdivision, from(pop)
tabulate census_division, matcell(F)
pmat ex3_19 F

use "$im/census2d", clear
psumm ex3_20 pop medage marr divr
generate marr_rate = marr/(pop/100000)
generate divr_rate = divr/(pop/100000)
foreach by in popsize region {
    foreach v in pop medage marr_rate divr_rate {
        forvalues g = 1/2 {
            quietly summarize `v' if `by' == `g'
            file write pfile "ex3_21_`by',m`g'_`v'," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
        }
        quietly regress `v' i.`by'
        quietly testparm i.`by'
        file write pfile "ex3_21_`by',p_`v'," %21.0g (r(p)) ",0" _n
    }
}

use "$im/bpress", clear
psumm ex3_22 bp bp0 sex agegrp when
table (sex) (agegrp), statistic(mean bp) nototal
table (sex agegrp) (when), statistic(mean bp) statistic(p50 bp) nototal
forvalues s = 0/1 {
    forvalues a = 1/3 {
        forvalues w = 1/2 {
            quietly summarize bp if sex == `s' & agegrp == `a' & when == `w', detail
            file write pfile "ex3_23,mean`s'`a'`w'," %21.0g (r(mean)) ",0" _n
            file write pfile "ex3_23,p50`s'`a'`w'," %21.0g (r(p50)) ",0" _n
        }
        quietly ttest bp if sex == `s' & agegrp == `a', by(when)
        file write pfile "ex3_24,before`s'`a'," %21.0g (r(mu_1)) ",0" _n
        file write pfile "ex3_24,after`s'`a'," %21.0g (r(mu_2)) ",0" _n
        file write pfile "ex3_24,p`s'`a'," %21.0g (r(p)) ",0" _n
    }
}

parity_close
