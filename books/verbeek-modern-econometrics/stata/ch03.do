* Verbeek, A Guide to Modern Econometrics, Chapter 3 (ch03.do).
clear all
do vb_setup.do
parity_open ch03

capture program drop nestedf
program define nestedf
    * nestedf <id> <rss_r> <df_r restricted> <rss_u> <df_r unrestricted>: R's anova F test
    args id rr dr ru du
    local q = `dr' - `du'
    local f = ((`rr' - `ru') / `q') / (`ru' / `du')
    pnum `id' F `f' p Ftail(`q',`du',`f')
end

* Tables 3.1-3.3: hedonic price functions
use "$dta/housing.dta", clear
generate double lnprice = ln(price)
generate double lnlotsize = ln(lotsize)
regress lnprice lnlotsize bedrooms bathrms airco
pex ex3_1
regress lnprice lnlotsize bedrooms bathrms airco driveway recroom fullbase gashw garagepl prefarea stories
pex ex3_2
test driveway recroom fullbase gashw garagepl prefarea stories
psc ex3_2_f r(F)
regress price lotsize bedrooms bathrms airco driveway recroom fullbase gashw garagepl prefarea stories
pex ex3_3

* Table 3.6: summary statistics by gender
use "$dta/bwages.dta", clear
tabstat wage educ exper, by(male) stat(mean sd) save
matrix S0 = r(Stat1)
matrix S1 = r(Stat2)
local out
forvalues g = 0/1 {
    local j = 0
    foreach v in wage educ exper {
        local ++j
        local out `out' mean_`v'_`g' S`g'[1,`j'] sd_`v'_`g' S`g'[2,`j']
    }
}
pnum ex3_6 `out'

* Tables 3.7-3.13: wage equations
regress wage male educ exper
pex ex3_7
generate double expersq = exper^2
regress wage male educ exper expersq
pex ex3_8
generate double lnexpersq = lnexper^2
regress lnwage male lneduc lnexper lnexpersq
pex ex3_9
test lnexper lnexpersq
psc ex3_9_f r(F)
regress lnwage male lneduc lnexper
pex ex3_10
local rss4 = e(rss)
local df4 = e(df_r)
regress lnwage i.educ male lnexper
pex ex3_11
local rss5 = e(rss)
local df5 = e(df_r)
nestedf ex3_11_f `rss4' `df4' `rss5' `df5'
regress lnwage i.educ male c.male#i(2/5).educ lnexper c.lnexper#c.male
pex ex3_12
nestedf ex3_12_f `rss5' `df5' `e(rss)' `e(df_r)'
regress lnwage i.educ male lnexper c.lnexper#i(2/5).educ
pex ex3_13

parity_close
