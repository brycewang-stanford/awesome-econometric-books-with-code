* Tennessee STAR, kindergarten: Krueger's percentile scores and imputed class
* ids, as in the MHE Data Archive's krueger.do (used by ch02.do and ch08.do).
* Leaves the kindergarten sample in memory.

* reading score: percentile in the regular classes
use "$mhe/webstar", clear
keep if cltypek > 1
keep if treadssk ~= .
sort treadssk
gen pread0 = 100*_n/_N
egen pread = mean(pread0), by(treadssk)
keep treadssk pread
sort tread
keep if tread ~= tread[_n-1]
tempfile tempr tempm
save `tempr'

* math score
use "$mhe/webstar", clear
keep if cltypek > 1
keep if tmathssk ~= .
sort tmathssk
gen pmath0 = 100*_n/_N
egen pmath = mean(pmath0), by(tmathssk)
keep tmathssk pmath
sort tmath
keep if tmath ~= tmath[_n-1]
save `tempm'

* merge percentile scores back on
use "$mhe/webstar", clear
keep if stark == 1
sort treadssk
merge treadssk using `tempr'
ipolate pread treadssk, gen(pr) epolate
drop _merge
sort tmathssk
merge tmathssk using `tempm'
ipolate pmath tmathssk, gen(pm) epolate
replace pm = 0 if pm < 0
drop _merge
egen pscore = rowmean(pr pm)

* make class ids
egen classid1 = group(schidkn cltypek)
egen cs1 = count(classid1), by(classid1)
egen classid2 = group(classid1 totexpk hdegk cladk) if cltypek==1 & cs >= 20
egen classid3 = group(classid1 totexpk hdegk cladk) if cltypek>1 & cs >= 30
gen temp = classid1*100
egen classid = rowtotal(temp classid2 classid3)
egen cs = count(classid), by(classid)

gen female = ssex == 2
gen nwhite = srace >= 2 & srace <= 6 if srace ~= .
