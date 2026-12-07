//  4 Verteilungen mit gleichem Mean und gleicher Standardabweichung

version 19.5
preserve

//  Create Data
//  ----------

clear
input x1
0 
2.5 
4 
5 
5.4 
5.6 
6 
7 
8.5 
11 
end

//  Store some results
summarize x1
local mean = r(mean)
local std = r(sd)

//  Variable 2
generate x2 = _n
egen z2 = std(x2)
replace x2 =  z2 * `std' + `mean' 
drop z2

//  Variable 3
generate x3 = x1 + x2^3
egen z3 = std(x3)
replace x3 = z3 * `std' + `mean'
drop z3

//  Variable 4
summarize x3, meanonly
generate x4 = r(max) + 1  - x3
egen z4 = std(x4)
replace x4 = z4 * `std' + `mean'
drop z4

// Reshape
gen id = _n
reshape long x, i(id) j(index)
lab var index "Variable"
lab val index index
lab def index 1 "Variable 1" 2 "Variable 2" 3 "Variable 3" 4 "Variable 4"

//  Define the lines 
gen  a = `mean' - `std'
gen  b = `mean' 
gen  c = `mean' + `std'

// The Graph
local lopt lpattern(dash) lwidth(thin) lcolor(black) 
local topt placement(12) size(vsmall) margin(bottom)

sort index id
graph twoway ///
  || line index a,  `lopt' ///
  || line index b,  `lopt' ///
  || line index c,  `lopt' ///
  || scatter index x, ms(O) mc(black) ///
  || , xlabel(0(4)12, nogrid)   ///
  text(1 `=`mean'-`std'' "Mean - Std.Dev", `topt') ///
  text(1 `=`mean'' "Mean",  `topt') ///
  text(1 `=`mean'+`std'' "Mean + Std.Dev", `topt') ///
  ylab(1(1)4, valuelabel) yscale(reverse) ytitle("")  ///
  legend(off) 

restore

exit








