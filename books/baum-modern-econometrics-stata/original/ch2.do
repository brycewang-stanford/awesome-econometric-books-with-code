set more off
clear all
set scheme stsj

use census2c
list, noobs separator(0)

sort region pop
list, noobs sepby(region)

use census2c, clear
describe

use census2a, clear
describe region
tabulate region

encode region, generate(cenreg)
tabulate cenreg

use census2c, clear
generate urbanized = popurb/pop
summarize urbanized

replace urbanized = 100*urbanized
summarize urbanized

gsort region -pop
list region state pop, sepby(region)

sort pop
list state region pop in 1/5
list state region pop in -5/l

gsort -pop
list state region pop in 1/5

generate medagel = medage if pop > 5000
sort state
list state region pop medagel, separator(0)

summarize medagel 
summarize medage if pop > 5000

generate smallpop = 0
replace smallpop = 1 if pop <= 5000
generate largepop = 0
replace largepop = 1 if pop > 5000
list state pop smallpop largepop, separator(0)

drop smallpop largepop

generate smallpop = (pop <= 5000)
generate largepop = (pop > 5000)

drop smallpop largepop

generate smallpop = (pop <= 5000) if !mi(pop) 
generate largepop = (pop > 5000) if !mi(pop)

summarize medage marr divr if region == 1
summarize medage marr divr if region == 2

by region, sort: summarize medage marr divr

tabstat medage, by(region) statistics(N mean sd min max) 

generate popsize = smallpop + 2*largepop
by region popsize, sort: summarize medage marr divr

label data "1980 US census data with population size indicators"

label variable smallpop "States with <= 5 million pop, 1980"
label variable largepop "States with > 5 million pop, 1980"
label variable popsize "Population size code"
label variable urbanized "Population in urban areas, %"
describe pop smallpop largepop popsize urbanized

describe region

label list cenreg

label define popsize 1 "<= 5 million" 2 "> 5 million"
label values popsize popsize

describe popsize

by popsize, sort: summarize medage

notes: Subset of census data, prepared on TS for chapter 2 
notes medagel: median age for large states only
notes popsize: variable separating states by population size
notes popsize: value label popsize defined for this variable
describe
notes


generate netmarr2x = cond(marr/divr > 2, 1, 2)
label define netmarr2xc 1 "marr > 2 divr" 2 "marr <= 2 divr"
label values netmarr2x netmarr2xc
tabstat pop medage, by(netmarr2x)

generate medagebrack = recode(medage,28,29,30,31,32,33)
tabulate medagebrack

histogram medagebrack, discrete frequency  ///
lcolor(black) fcolor(gs15) addlabels ///
addlabopts(mlabposition(6)) xtitle(Upper limits of median age) ///
title(Northeast and north central states: Median age) 

gsort region -pop
by region: generate totpop = sum(pop)
list region state pop totpop, sepby(region)

by region: list region totpop if _n == _N

by region: egen meanpop = mean(pop)
list region state pop meanpop, sepby(region)

by region popsize, sort: egen meanpop2 = mean(pop)
list region popsize state pop meanpop2, sepby(popsize)

use gdp4cty, clear
local country US UK DE FR
local cc 1
foreach c of local country {
generate double `c'gdp = gdp`cc'
local ++cc
}
foreach c in US UK DE FR {
generate double lngdp`c' = log(`c'gdp)
summarize lngdp`c' 
}

use census2b, clear
summarize pop
return list

local smean = `r(mean)'/`r(sd)'
display "The standardized mean is `smean' = `r(mean)'/`r(sd)'"

use census2b, clear
describe

summarize pop-drate

mean pop medage
ereturn list


codebook

use census2b, clear
list if ~inrange(pop, 300000, 3e7)
assert inrange(pop, 300000, 3e7)

list if ~inrange(drate, 109, 104+145)
assert ~inrange(drate, 109, 104+145)

use census2b, clear
list state if mi(region)
tabulate region
assert !missing(region)

use census2b, clear
duplicates list state
duplicates report state
assert r(unique_value) == r(N)

local country US UK DE FR
local ctycode 111 112 136 134
display "`country'"
display "`ctycode'"


local count 0
local country US UK DE FR
foreach c of local country {
local count = `count'+1
display "Country `count' : `c'"
} 

local count 0
local country US UK DE FR
foreach c of local country {
local count = `count'+1
local newlist "`newlist' `count' `c'"
} 
display "`newlist'"

use gdp4cty, clear
local country US UK DE FR
foreach c of local country {
tsline gdp if cty=="`c'", title("GDP for `c'")
}

local country US UK DE FR
foreach c of local country {
tsline gdp if cty=="`c'", title("GDP for `c'") nodraw name(`c',replace)
}
graph combine `country', title("Gross domestic product, 1971Q1–1995Q4")

use gdp4cty, clear
forvalues i = 1/4 {
generate double lngdp`i' = log(gdp`i')
summarize lngdp`i' 
}

use gdp4cty, clear
generate double gdptot = 0
foreach c of varlist gdp? {
quietly replace gdptot = gdptot + `c'
}
summarize gdp? gdptot



use gdp4cty, clear
local country US UK DE FR
local yrlist 1995 1999
forvalues i = 1/4 {
local cname: word `i' of `country'
foreach y of local yrlist {
   rename gdp`i'_`y' gdp`cname'_`y'
   }
}
summarize gdpUS*


local country US UK DE FR
local wds: word count `country'
display "There are `wds' countries:"
forvalues i = 1/`wds' {
local wd: word `i' of `country'
display "Country `i' is `wd'"
}


use gdp4cty, clear
scalar root2 = sqrt(2.0)
generate double rootGDP = gdp*root2





webuse grunfeld, clear
tsset
summarize mvalue invest kstock

collapse (mean) mvalue (sum) totinvYr=invest (mean) kstock, by(year)
preserve
tsline mvalue totinvYr kstock, title(Time-series data from Grunfeld) scheme(stmono2)


use bpress, clear
bysort sex agegrp: summarize bp

use bpress, clear
statsby mean=r(mean) sd=r(sd) n=r(N), by(agegrp sex) saving(bpstats, replace): summarize bp
use bpstats, clear
list, noobs sepby(agegrp)

python query

python 
2**16
end
python: 2**16

which jl
jl: 2^16

mata
2^16
end

use expdata
list exp*, sep(0)
local defl 87.6 97.4 103.5 110.1 117.4

mata: expend = st_view(X=., ., "exp1994 exp1997 exp2001 exp2003 exp2005"); D = 0.01 :* strtoreal(tokens(st_local("defl"))); X[.,.] = X :/ D

rename exp* rexp*
list rexp*, sep(0)

