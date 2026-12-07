* Scatterplots of Anscombe-Quartett

version 19.5
preserve
use anscombe, clear

gen id = _n
reshape long y x, i(id) j(dataset)

label define dataset ///
  1 "y1 on x1" ///
  2 "y2 on x2" ///
  3 "y3 on x3" ///
  4 "y4 on x4" 
label value dataset dataset

graph twoway /// 
  || scatter y x, msize(*1.4)  /// 
  || lfit y x ///
  || , xtitle("") by(dataset, legend(off) note("")) 

restore
exit



