set more off

clear all

local country US UK DE FR
local ctycode 111 112 136 134
display "`country'"
display "`ctycode'"

local count 0
local country US UK DE FR
foreach c of local country {
local count `count' + 1
display "Country `count' : `c'"
} 

local count 0
local country US UK DE FR
foreach c of local country {
local count = `count' + 1
display "Country `count' : `c'"
} 

local count 0
local country US UK DE FR
foreach c of local country {
local count = `count' + 1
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
tsline gdp if cty=="`c'", title("GDP for `c'") ///
nodraw xtitle("") ytitle("") name(`c',replace)
}
graph combine `country', title("Gross domestic product, 1971Q1–1995Q4")
	
local country US UK DE FR
local wds: word count `country'
display "There are `wds' countries:"
forvalues i = 1/`wds' {
	local wd: word `i' of `country'
	display "Country `i' is `wd'"
}

use gdp4cty, clear
scalar root2 = sqrt(2.0)
generate double rootGDP = gdp * root2

use gdp4cty, clear
forvalues i = 1/4 {
	generate double lngdp`i' = log(gdp`i')
	summarize lngdp`i' 
}

use gdp4cty, clear
forvalues y = 1995(2)1999 {
	forvalues i = 1/4 {
		summarize gdp`i'_`y' 
	}
}

sysuse lifeexp, clear
foreach v of varlist lexp-safewater {
	summarize `v'
	correlate popgrowth `v' 
	scatter popgrowth `v'
}

use gdp4cty, clear
local ctycode 111 112 136 134
local i 0
foreach c of local ctycode {
	local ++i
	local rc "`rc' (`i'=`c')"
}
display "`rc'"
recode cc `rc', gen(newcc)
tabulate newcc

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

use abdata, clear
describe
return list
local sb: sortedby
display "dataset sorted by : `sb'"

summarize emp, detail
return list
scalar iqr = r(p75) - r(p25)
display "IQR = " iqr
scalar semean = r(sd)/sqrt(r(N))
display "Mean = " r(mean) " S.E. = " semean

use abdata, clear
tsset
return list

generate lowind = (ind<6)
ttest emp, by(lowind)
return list

regress emp wage cap
ereturn list
local regressors: colnames e(b)
display "Regressors: `regressors'"

matrix list r(table)

capture program drop semean
*! semean  v1.0.1  CFBaum  01mar2025
program define semean, rclass
	version 19.5
	syntax varlist(max=1 numeric)
	quietly summarize `varlist'
	scalar semean = r(sd)/sqrt(r(N))
	display _n "Mean of `varlist' = " r(mean) " S.E. = " semean
	return scalar semean = semean
	return scalar mean = r(mean)
	return local var `varlist'
end
use abdata, clear
semean emp
return list

use abdata, clear
capture program drop semean
*! semean  v1.0.2  CFBaum  01mar2025
program define semean, rclass
	version 19.5
	syntax varlist(max=1 numeric) [if] [in] [, noPRInt]
	marksample touse
	quietly summarize `varlist' if `touse'
	scalar semean = r(sd)/sqrt(r(N))
	if ("`print'" != "noprint") {
		display _n "Mean of `varlist' = " r(mean) ///
		" S.E. = " semean
	}
	return scalar semean = semean
	return scalar mean = r(mean)
	return scalar N = r(N)
	return local var `varlist'
end

semean emp
return list
semean emp if year < 1982, noprint
return list

use abdata, clear
capture program drop semean
*! semean  v1.0.3  CFBaum  01mar2025
program define semean, rclass byable(recall) sortpreserve
	version 19.5
	syntax varlist(max=1 ts numeric) [if] [in] [, noPRInt]
	marksample touse
	quietly summarize `varlist' if `touse'
	scalar semean = r(sd)/sqrt(r(N))
	if ("`print'" != "noprint") {
		display _n "Mean of `varlist' = " r(mean) ///
		" S.E. = " semean
	}
	return scalar semean = semean
	return scalar mean = r(mean)
	return scalar N = r(N)
	return local var `varlist'
end

semean D.emp 
semean emp if year == 1982
by year, sort: semean emp

capture program drop semean
*! semean  v1.1.0  CFBaum  01mar2025
program define semean, rclass byable(recall) sortpreserve
	version 19.5
	syntax varlist(max=1 ts numeric) [if] [in] ///
		[, noPRInt FUNCtion(string)]
	marksample touse
	tempvar target
	if "`function'" == "" {
		local tgt "`varlist'"
	}
	else {
		local tgt "`function'(`varlist')"
	}
	capture tsset
	capture generate double `target' = `tgt' if `touse'
	if _rc > 0 {
		display as err "Error: bad function `tgt'"
		error 198
		}
	quietly summarize `target' 
	scalar semean = r(sd)/sqrt(r(N))
	if ("`print'" != "noprint") {
		display _n "Mean of `tgt' = " r(mean) ///
		" S.E. = " semean
	}
	return scalar semean = semean
	return scalar mean = r(mean)
	return scalar N = r(N)
	return local var `tgt'
end

tsset
semean emp
semean emp, func(sqrt)
semean emp if year == 1982, func(log)
return list
semean D.emp if year == 1982, func(log)
return list


* define the Mata averageper function
version 19.5
mata:
        void averageper(string scalar vname, real scalar per, string scalar touse)
        {
// define objects used in function        
        string scalar vnew 
        real scalar divisor 
        real scalar resindex
        real matrix v1
        real matrix v3
// construct the new variable name from original name and per
        vnew = vname + "A" + strofreal(per)
// access the Stata variable, honoring any if or in conditions
        v1 = st_data(.,vname,touse)
// verify that per is appropriate
        if (per <= 0 | per > rows(v1)) {
        	_error("per must be > 0 and < nobs.")
        	}
// verify that nobs is a multiple of per
        if (mod(rows(v1),per) != 0) {
        	_error("nobs must be a multiple of per.")
        	}
// reshape the column vector into nobs/per rows and per columns
// postmultiply by a per-element row vector with values 1/per 
        divisor = 1/per
        v3 = colshape(v1',per) * J(per,1,divisor)
// add the new variable to the current Stata data set
        resindex = st_addvar("float",vnew)
// store the calculated values in the new Stata variable
        st_store((1,rows(v3)),resindex,v3)
        }
end

// save the compiled averageper function 
mata: mata mosave averageper(), replace

* define the Stata averageper wrapper command
*! averageper 1.0.0  CFBaum 01mar2025
program averageper, rclass
	version 19.5
	syntax varlist(max=1 numeric) [if] [in], per(integer)
// honor if and in conditions if provided
	marksample touse
// pass the variable name, per, and touse to the Mata function 
	mata: averageper("`varlist'",`per',"`touse'")
end

webuse urates, clear
tsset
describe tenn
averageper tenn, per(3)  // calculate quarterly averages
averageper tenn, per(12) // calculate annual averages
summarize tenn*

tsmktim quarter, start(1978q1) // create quarterly calendar var
tsmktim year, start(1978)      // create annual calendar var
list t tenn quarter tennA3 year tennA12 in 1/12, sep(3)

webuse urates, clear
foreach v of varlist tenn-arkansas {
	averageper `v', per(3)
}
summarize tenn* missouri* kentucky* indiana* illinois* arkansas*
