* Facure, Chapter 22 -- Debiased/Orthogonal Machine Learning (ch22.do).
clear all
do fb_setup.do
parity_open ch22

fbcsv ice_cream_sales.csv
regress sales i.weekday temp cost
pex ex22_1
predict double sales_res, residuals
regress price i.weekday temp cost
pex ex22_2
predict double price_res, residuals
regress sales_res price_res
lincom price_res
plc ex22_3
regress sales i.weekday price temp cost
pex ex22_4
drop sales_res price_res

* cross-fitting with the book's folds: five consecutive blocks
gen fold = floor((_n - 1)/(_N/5)) + 1
ddml init partial, foldvar(fold)
ddml E[Y|X]: reg sales temp weekday cost
ddml E[D|X]: reg price temp weekday cost
ddml crossfit
* ddml adds a constant to the final regression and the HC1 factor n/(n-2) to its
* variance: by default the standard error is .1475643. Here the regression has no
* constant, and the factor n/(n-1) is taken out, as in Python's DoubleML.
ddml estimate, robust noconstant
file write pfile "ex22_5,price," %21.0g (_b[price]) "," %21.0g (_se[price]*sqrt((e(N) - 1)/e(N))) _n

* the same residuals by hand
gen double sales_hat = .
gen double price_hat = .
forvalues k = 1/5 {
    quietly regress sales temp weekday cost if fold != `k'
    quietly predict double h if fold == `k', xb
    quietly replace sales_hat = h if fold == `k'
    drop h
    quietly regress price temp weekday cost if fold != `k'
    quietly predict double h if fold == `k', xb
    quietly replace price_hat = h if fold == `k'
    drop h
}
gen double sales_res = sales - sales_hat
gen double price_res = price - price_hat
regress sales_res price_res
pex ex22_6

* R-learner
regress sales_res i.weekday c.price_res i.weekday#c.price_res temp cost c.price_res#c.temp c.price_res#c.cost
pex ex22_7
fbcsv ice_cream_sales_rnd.csv
gen double cate = _b[price_res] + _b[c.price_res#c.temp]*temp + _b[c.price_res#c.cost]*cost
forvalues d = 2/7 {
    replace cate = cate + _b[`d'.weekday#c.price_res] if weekday == `d'
}
replace cate = round(cate, 1e-8)
gaincurve ex22_8 sales price cate

parity_close
