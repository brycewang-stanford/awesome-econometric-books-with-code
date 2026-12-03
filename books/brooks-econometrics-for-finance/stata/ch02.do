* Brooks, Chapter 2 -- summary statistics (ch02.do)
clear all
do bf_setup.do
parity_open ch02

capture program drop pmom
program define pmom
    * pmom <id> <var> [n]: the moments sp.sumstats reports and pandas' adjusted ones
    syntax anything
    gettoken id anything : anything
    gettoken v n : anything
    quietly summarize `v', detail
    local N = r(N)
    local g1 = r(skewness)
    local b2 = r(kurtosis)
    local G1 = `g1'*sqrt(`N'*(`N'-1))/(`N'-2)
    local G2 = (`N'-1)/((`N'-2)*(`N'-3))*((`N'+1)*(`b2'-3)+6)
    * percentiles as sp.sumstats (linear interpolation, numpy's default)
    foreach p in 25 50 75 {
        quietly _pctile `v', percentiles(`p')
        local q`p' = r(r1)
    }
    preserve
    quietly keep if !missing(`v')
    sort `v'
    foreach p in 25 50 75 {
        local h = (`N'-1)*`p'/100 + 1
        local lo = floor(`h')
        local hi = min(`lo'+1, `N')
        local q`p' = `v'[`lo'] + (`h'-`lo')*(`v'[`hi']-`v'[`lo'])
    }
    restore
    quietly summarize `v', detail
    if "`n'" != "" pnum `id' n r(N)
    pnum `id' mean r(mean) sd r(sd) skew r(skewness) kurt r(kurtosis) skew_pd `G1' kurt_pd `G2' min r(min) p25 `q25' p50 `q50' p75 `q75' max r(max)
end

* 2.7 the two fund managers (typed from the guide)
input year ricky steve rrank srank
2005 24 9 2 3
2006 18 7 3 4
2007 4 5 7 6
2008 -23 -8 13 13
2009 -12 -3 11 12
2010 1 3 8 8
2011 7 4 6 7
2012 12 2 5 10
2013 -6 3 9 8
2014 -14 6 12 5
2015 -7 2 10 10
2016 56 19 1 1
2017 14 12 4 2
end
pmom sec2_7_ricky ricky
pmom sec2_7_steve steve
quietly correlate year ricky steve rrank srank
matrix C = r(C)
forvalues i = 1/5 {
    forvalues j = 1/`=`i'-1' {
        pnum sec2_7_corr r`i'`j' C[`i',`j']
    }
}

* IRR: root of sum c_t x^t in x = 1/(1+r)
mata: r = polyroots((-107, 5, 5, 5, 5, 105))
mata: x = select(Re(r), abs(Im(r)) :< 1e-12 :& Re(r) :> 0)
mata: st_numscalar("irr", 1/x[1] - 1)
psc sec2_7_irr scalar(irr)

* 2.8 UK house prices
use "$bf/UKHP.dta", clear
rename average_house_price hp
gen double dhp = 100*ln(hp/hp[_n-1])
pmom sec2_8_hp hp n
pmom sec2_8_dhp dhp n

parity_close
