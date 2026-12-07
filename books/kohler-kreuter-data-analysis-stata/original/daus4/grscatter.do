* Scatterplots for Introduction to Regression

version 19.5
preserve
set more off
use who, clear

// Midpoints between men and women
gen childmort = (childmort_f + childmort_m)/2
gen literacy = (literacy_f + literacy_m)/2
gen mortality = (mortality_f + mortality_m)/2

// Find latest valid observation for each country

local i 1
foreach pair in ///
  "lifeexp_f lifeexp_m" ///
  "childmort literacy" ///
  "mortality hexp" {
	egen valid`i' = rownonmiss(`pair')
	bys valid`i' cntry (year): gen select`i' = _n==_N & valid`i'==2
	local i = `i'+1
}

// Use recent years only
keep if year>=2015

// Store information on the year being used
forv i=1/3 {
	sum year if select`i'
	local year`i' = cond(r(sd)==0,"`=r(mean)'",">`=round(r(mean),1)'")
}

// Graph it
graph twoway ///
   || lfit lifeexp_f lifeexp_m                           ///
   || scatter lifeexp_f lifeexp_m, mlcolor(black) ms(Oh) ///
   || if select1, nodraw xtitle("Male life expectancy")   ///
     ytitle("Female life expectancy") legend(off)    ///
     name(g1, replace) 

graph twoway ///
  || lfit childmort literacy     ///
  || scatter childmort literacy, mlcolor(black) ms(Oh) ///
  || if select2, nodraw  xtitle(Literacy in %) ///
  ytitle(Child mortality per 1000) ///
  name(g2, replace) legend(off)

graph twoway ///
  || lfit mortality hexp     ///
  || scatter mortality hexp, mlcolor(black) ms(Oh) ///
  || if select3, nodraw  ///
  ytitle(Adult mortality)  ///
  xtitle(Health expenditures)  ///
  name(g3, replace) legend(off)
graph combine g1 g2 g3, rows(3) ysize(8) 

restore
