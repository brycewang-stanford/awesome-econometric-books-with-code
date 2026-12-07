* Scatterplots of Anscombe-Quartett

version 19.5
preserve
use anscombe, clear

gen id = _n
reshape long y x, i(id) j(dataset)

label define dataset ///
  1 "RvF Plot of y1 on x1" ///
  2 "RvF Plot of y2 on x2" ///
  3 "RvF Plot of y3 on x3" ///
  4 "RvF Plot of y4 on x4" 
label value dataset dataset

gen resid = .
gen yhat = .
forv i = 1/4 {
	regress y x if dataset == `i'
	replace yhat = _b[_cons] + _b[x]*x if dataset == `i'
   replace resid = y - yhat if dataset == `i'
}


graph twoway /// 
  || scatter resid yhat, msize(*1.4)   /// 
  || , yline(0) xtitle("Fitted values") ytitle("Residuals") ///
  by(dataset, legend(off) note("")) 

restore
exit

