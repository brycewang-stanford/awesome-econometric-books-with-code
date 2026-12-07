version 19.5

// Load Data
use sex ybirth yedu emp income using data1, clear
drop if mi(sex,ybirth,yedu,emp,income)

// Obtain TSS
summarize income
gen tss = (income - r(mean))^2
summarize tss, meanonly
local tss = r(sum)

// Loop over variables
local i 1
gen rss = . 
gen splitname = ""
gen r2 = .
foreach var of varlist sex ybirth yedu emp {
	levelsof `var', local(K) 
	foreach k of local K {
		summarize income if `var' == `k', meanonly
		replace rss = (income - r(mean))^2 if `var' == `k'

		summarize income if `var' != `k', meanonly
		replace rss = (income - r(mean))^2 if `var' != `k'

		summarize rss, meanonly

		replace splitname = "`var'==`k'" in `i'
		replace r2 = (`tss' - r(sum))/`tss' in `i++'
	}
}

keep splitname r2
drop if splitname == ""
sort r2
exit

