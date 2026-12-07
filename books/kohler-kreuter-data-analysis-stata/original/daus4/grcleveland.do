* Produces Figure with Elements of Stata-Graphs

version 19.5

preserve
use data1 if hhsize == 1 & rent < 2000, clear

keep if !missing(size,rent)
generate rentout = rent  ///
  if (rent > 1500 & size < 1000) ///
  | (rent < 500 & size > 1750)

gen label = strofreal(hid2020,"%10.0f") if !mi(rentout) 

summarize rent, meanonly
local miny = r(min)-50
local maxy = r(max)+50
summarize size, meanonly
local minx = r(min)-30
local maxx = r(max)+30

local dataregion "msymbol(i) connect(l) lpattern(dash)"

twoway  ///
  || sc rent rentout size, xaxis(1,2) yaxis(1,2) ms(oh o) mcolor(fg%60 fg) ///
  mlabel(label label)  mlabpos(3)   ///
  || scatteri  `miny' `minx' `maxy' `minx', `dataregion'   ///
  || scatteri  `maxy' `minx' `maxy' `maxx', `dataregion'   ///
  || scatteri  `maxy' `maxx' `miny' `maxx', `dataregion'   ///
  || scatteri  `miny' `maxx' `miny' `minx', `dataregion'   ///
  || scatteri   ///
  -700   -550 "Axis titles"                 /// 
  -380   -310 "Axis labels"                 ///
  -900   2250 "Legend"                      ///
  -600   2000 "{it:X} axis"                 ///
  -600   2520 "Tick lines"                  ///
  1800   -550 "{it:Y} axis"                 ///
  2500   -500 "Plot region"                 /// 
  2500     50 "Data region"                 ///
  2500    500 "Grid lines"                  ///
  2500   1100 "Marker symbols"              ///
  2500   1850 "Marker labels"               ///
  , msymbol(i) mlabcolor(black)             ///
  || pcarrowi 								   /// 
  -650  -350    500   -260     /// Y-axis title 
  -650  -350   -355   1000     /// X-axis title 
  -320   -45    -50   -170     /// Y-axis label
  -320   -40   -210    415     /// X-axis label
  -900  2250   -700   1850     /// Legend
  -600  2000   -100   1650     /// X axis
  -500  2680   -150   2250     /// Tick lines
  -500  2680      0   2600     /// 
  1800  -300   1650    -55     /// Y axis
  2450  -300   2100    -60     /// Plot region 
  2450   250  `maxy' `minx'    /// Data region 
  2450   650   1750    500     /// Grid lines  
  2450   655   1500   650     ///  
  2450  1250   1950   900      /// Marker symbols 
  2450  1255   1280   1470     /// 
  2450  2010   535    1980     /// Marker labels
  2450  2015   322    2250     /// 
  , lstyle(p1) lcolor(black) lwidth(medthin) mcolor(black) ||  ///
  , graphregion(margin(vlarge))                       ///
  ytitle(Rent (monthly), axis(1)) xtitle(Home size, axis(1)) ///
  ylabel(0(500)2000, grid axis(1)) xlabel(0(500)2500, grid axis(1)) ///
  ytick(0(250)2000, axis(1)) xtick(0(250)2500, axis(1)) ///
  xscale(range(0 2500) axis(1)) yscale(range(0 1200) axis(1)) ///
  ytitle("", axis(2)) xtitle("", axis(2)) ///
  ylabel(none, axis(2)) xlabel(none, axis(2))  ///
  ytick(0(250)1500, axis(2)) xtick(0(250)2500, axis(2)) ///
  xscale(range(0 2500) axis(2)) yscale(range(0 2000) axis(2)) ///
  legend(order( 1 2) label(1 "All clear") label(2 "Suspicious")) ///
  scheme(s1mono) 


_gm_edit .Graph.plotregion1.yscale.min    =  0          // get back axis
_gm_edit .Graph.plotregion1.yscale.curmin =  0          // scaling for
_gm_edit .Graph.plotregion1.xscale.min    =  0          // scatter only
_gm_edit .Graph.plotregion1.xscale.curmin =  0

_gm_edit .Graph.plotregion1.yscale.max    = 2000
_gm_edit .Graph.plotregion1.yscale.curmax = 2000
_gm_edit .Graph.plotregion1.xscale.max    = 2500
_gm_edit .Graph.plotregion1.xscale.curmax = 2500

graph display

