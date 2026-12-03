* CORE Doing Economics, Project 3 -- the sugar tax (ch03.do).
clear all
do ce_setup.do
parity_open ch03

import excel using "$ce/Dataset Project 3.xlsx", sheet("Data") firstrow clear
replace time = "MAR2016" if time == "MAR2015"

* 3.1 counts and cross-tabulations
quietly tabulate store_id
scalar stores = r(r)
quietly tabulate product_id
pnum sec3_1_counts stores stores products r(r)
tabulate store_type time, matcell(M)
pmat sec3_1_tab_store M n
tabulate type time, matcell(M)
pmat sec3_1_tab_type M n

* complete product-store pairs, standard products
bysort product_id store_id time: gen byte first = _n == 1
by product_id store_id: egen nper = total(first)
quietly tabulate time
keep if nper == r(r) & supp == 0
pcol sec3_1_avg_price mean price_per_oz, by(taxed store_type time)
pcol sec3_1_n count price_per_oz, by(taxed store_type time)
preserve
collapse (mean) p = price_per_oz, by(taxed store_type time)
reshape wide p, i(taxed store_type) j(time) string
sort taxed store_type
forvalues j = 1/`=_N' {
    file write pfile "sec3_1_changes,d1_`j'," %21.0g (pJUN2015[`j'] - pDEC2014[`j']) ",0" _n
}
forvalues j = 1/`=_N' {
    file write pfile "sec3_1_changes,d2_`j'," %21.0g (pMAR2016[`j'] - pDEC2014[`j']) ",0" _n
}
restore

* large supermarkets, December 2014 to June 2015
keep if store_type == 1
keep store_id product_id taxed time price_per_oz
reshape wide price_per_oz, i(store_id product_id taxed) j(time) string
ttest price_per_ozJUN2015 == price_per_ozDEC2014 if taxed == 1
ptt sec3_1_ttest_taxed
gen double d = price_per_ozJUN2015 - price_per_ozDEC2014
ttest d == 0 if taxed == 0
ptt sec3_1_ttest_untaxed
ttest d, by(taxed) unequal reverse
ptt sec3_1_ttest_diff

* 3.2 point-of-sale prices
use "$ce/public_use_weighted_prices.dta", clear
pcol sec3_2_pos_mean mean price, by(year month location tax)

parity_close
