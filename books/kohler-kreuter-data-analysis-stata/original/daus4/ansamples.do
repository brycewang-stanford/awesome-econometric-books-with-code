// Sampling distributions by sampling methods
// ------------------------------------------
// ukohler@uni-potsdam.de

version 19.5
set more off
set seed 19670407
preserve

// Get data and store true value
use ybirth state psu using data1, clear
summarize ybirth, meanonly
local true = r(mean)

// 25 fictive Strata differing in age
gen x = ybirth + rnormal(0,25)
sum x, meanonly
replace x = autocode(x,20,r(min),r(max))
egen byte strata = group(x)
drop x

// Some information needed for sampling/estimation
bys psu: gen size = _N
sum size, meanonly
local avgclustersize = round(100/r(mean),1)

gen weight1 = size/`avgclustersize'  
bys strata: gen weight2 = _N/4  // I draw 7 obs for each strata below

tempname samples
tempfile pop
save `pop', replace

// Define postfile
tempfile post
postfile `samples' str30 sample srs mean using `post'

// Draw random samples
drop _all
quietly forvalues i = 1/1000 {

	// SRS
	use `pop'
	gsample 100, wor
	summarize ybirth, meanonly
	local srs = r(mean)
	drop _all
	
	// Cluster
	use `pop'
	gsample `avgclustersize', cluster(psu) wor
	summarize ybirth, meanonly
	post `samples' ("Cluster") (`srs') (r(mean)) 
	drop _all
	
	// Two-stage
	use `pop'
	gsample 33, cluster(psu) wor
	gsample 3, strata(psu) 
	summarize ybirth, meanonly
	post `samples' ("Two-stage") (`srs') (r(mean)) 

	summarize ybirth [aw=weight1], meanonly
	post `samples' ("Two-stage (weighted)") (`srs') (r(mean)) 
	drop _all
	
	// PPS
	use `pop'
	gsample 100 [w=size]
	summarize ybirth, meanonly
	post `samples' ("PPS") (`srs') (r(mean)) 
	drop _all
	
	// Strata
	use `pop'
	gsample 5, strata(strata)
	summarize ybirth, meanonly
	post `samples' ("Strata") (`srs') (r(mean)) 

	summarize ybirth [aw=weight2], meanonly
	post `samples' ("Strata (weighted)") (`srs') (r(mean)) 
	drop _all
}

postclose `samples'

// Process postfile
use `post', replace

label define Sample 1 "Cluster" 2 "Two-stage" 3 "Two-stage (weighted)" ///
  4 "PPS" 5 "Strata" 6 "Strata (weighted)"
encode sample, gen(Sample) label(Sample)

// Produce figure
twoway  ///
  || kdensity srs, lcolor(gs8) lpattern(solid)     ///
  || kdensity mean, lcolor(black) lpattern(solid) lwidth(*1.5)   ///
  || , by(Sample, legend(off) note("") ) ///
  xline(`true') ylab(0(.05).30)  ///
  xtitle(Mean year of birth)

exit

  
  
