* Baum, IMEUS 2e, Chapter 2 -- working with economic and financial data
* (author's ch2.do). Numbered ex2_1, ex2_2, ... in the order of the do-file.
* Listings, describe, notes and graphs are not exported; the summaries,
* tabulations and the variables the do-file creates are. The deliberately
* failing assert commands are replaced by count, which shows the same.
clear all
do bm_setup.do
parity_open ch02

use "$im/census2c", clear
psumm ex2_1 pop popurb medage marr divr

use "$im/census2a", clear
encode region, generate(cenreg)
tabulate cenreg, matcell(F)
pmat ex2_2 F

use "$im/census2c", clear
generate urbanized = popurb/pop
psumm ex2_3 urbanized
replace urbanized = 100*urbanized
psumm ex2_4 urbanized

generate medagel = medage if pop > 5000
psumm ex2_5 medagel
psumm ex2_6 medage if pop > 5000

generate smallpop = (pop <= 5000) if !mi(pop)
generate largepop = (pop > 5000) if !mi(pop)
forvalues r = 1/2 {
    psumm ex2_7_r`r' medage marr divr if region == `r'
}
generate popsize = smallpop + 2*largepop
forvalues r = 1/2 {
    forvalues p = 1/2 {
        capture noisily psumm ex2_8_r`r'p`p' medage marr divr if region == `r' & popsize == `p'
    }
}
forvalues p = 1/2 {
    psumm ex2_9_p`p' medage if popsize == `p'
}

generate netmarr2x = cond(marr/divr > 2, 1, 2)
forvalues k = 1/2 {
    psumm ex2_10_k`k' pop medage if netmarr2x == `k'
}

generate medagebrack = recode(medage,28,29,30,31,32,33)
tabulate medagebrack, matcell(F)
pmat ex2_11 F

gsort region -pop
by region: generate totpop = sum(pop)
mkmat totpop, matrix(T)
pmat ex2_12 T
by region: egen meanpop = mean(pop)
mkmat meanpop, matrix(T)
pmat ex2_13 T
by region popsize, sort: egen meanpop2 = mean(pop)
sort state
mkmat meanpop2, matrix(T)
pmat ex2_14 T

use "$im/gdp4cty", clear
local country US UK DE FR
local cc 1
foreach c of local country {
    generate double `c'gdp = gdp`cc'
    local ++cc
}
foreach c in US UK DE FR {
    generate double lngdp`c' = log(`c'gdp)
}
psumm ex2_15 lngdpUS lngdpUK lngdpDE lngdpFR

use "$im/census2b", clear
summarize pop
pnum ex2_16 mean r(mean) sd r(sd) smean r(mean)/r(sd)
psumm ex2_17 pop medage drate
mean pop medage
pex ex2_18

count if ~inrange(pop, 300000, 3e7)
local n1 = r(N)
count if ~inrange(drate, 109, 104+145)
local n2 = r(N)
count if mi(region)
local n3 = r(N)
duplicates report state
pnum ex2_19 pop_out `n1' drate_out `n2' region_mi `n3' unique r(unique_value) N r(N)

use "$im/gdp4cty", clear
forvalues i = 1/4 {
    generate double lngdp`i' = log(gdp`i')
}
psumm ex2_20 lngdp1 lngdp2 lngdp3 lngdp4
generate double gdptot = 0
foreach c of varlist gdp? {
    quietly replace gdptot = gdptot + `c'
}
psumm ex2_21 gdp1 gdp2 gdp3 gdp4 gdptot

use "$im/gdp4cty", clear
local country US UK DE FR
local yrlist 1995 1999
forvalues i = 1/4 {
    local cname: word `i' of `country'
    foreach y of local yrlist {
        rename gdp`i'_`y' gdp`cname'_`y'
    }
}
psumm ex2_22 gdpUS_1995 gdpUS_1999

use "$im/gdp4cty", clear
scalar root2 = sqrt(2.0)
generate double rootGDP = gdp*root2
psumm ex2_23 rootGDP

use "$wu/grunfeld", clear
tsset
psumm ex2_24 mvalue invest kstock
collapse (mean) mvalue (sum) totinvYr=invest (mean) kstock, by(year)
psumm ex2_25 mvalue totinvYr kstock

use "$im/bpress", clear
statsby mean=r(mean) sd=r(sd) n=r(N), by(agegrp sex) saving("`c(tmpdir)'/bpstats", replace): summarize bp
use "`c(tmpdir)'/bpstats", clear
sort agegrp sex
foreach v in mean sd n {
    mkmat `v', matrix(T)
    pmat ex2_26_`v' T
}

use "$im/expdata", clear
local defl 87.6 97.4 103.5 110.1 117.4
mata: expend = st_view(X=., ., "exp1994 exp1997 exp2001 exp2003 exp2005"); D = 0.01 :* strtoreal(tokens(st_local("defl"))); X[.,.] = X :/ D
rename exp* rexp*
psumm ex2_27 rexp1994 rexp1997 rexp2001 rexp2003 rexp2005

parity_close
