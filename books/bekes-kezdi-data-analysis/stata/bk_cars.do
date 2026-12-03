* The authors' used-car sample (ch13-used-cars.do, ch14-used-cars-log.do),
* with rowid = the row of the raw file (for the shared cross-validation folds).
use "$bk/used-cars_2cities_prep.dta", clear
generate rowid = _n
drop if Hybrid==1
drop Hybrid
keep if fuel=="gas"
drop if condition=="new"
drop if condition=="fair"
drop if price<500
drop if price>25000
drop if odometer>100
drop if price<1000 & (condition=="like new" | age<8)
drop if price==.
drop if transmission =="manual"
drop pricestr
drop if type=="truck"
generate chicago=area=="chicago"
keep if chicago==1
generate cond_excellent = condition=="excellent"
generate cond_good = condition=="good"
generate cond_likenew = condition=="like new"
generate cylind6 = cylinders=="6 cylinders"
generate agesq=age^2
generate agecu=age^3
generate odometersq=odometer^2
