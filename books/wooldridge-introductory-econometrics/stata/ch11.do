* Wooldridge, Introductory Econometrics (7e), Chapter 11 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch11.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch11

* Example 11.4: efficient markets hypothesis
bcuse nyse, clear nodesc
tsset t
regress return L.return
pex ex11_4
regress return L.return L2.return
pex ex11_4_ar2
test L.return L2.return
psc ex11_4_f r(F)

* Example 11.5: expectations augmented Phillips curve
bcuse phillips, clear nodesc
tsset year
regress D.inf unem if year <= 1996
pex ex11_5
nlcom -_b[_cons] / _b[unem]
matrix nr = r(b)
psc ex11_5_natural nr[1,1]

* Example 11.6: fertility in first differences
bcuse fertil3, clear nodesc
tsset year
regress gfr L.gfr
pex ex11_6_ar_gfr
regress pe L.pe
pex ex11_6_ar_pe
regress D.gfr D.pe
pex ex11_6
regress D.gfr D.pe LD.pe L2D.pe
pex ex11_6_lags

* Example 11.7: wages and productivity
bcuse earns, clear nodesc
tsset year
* Recompute the stored float logs in double precision, as np.log() does.
foreach v in hrwage outphr {
    recast double l`v'
    replace l`v' = ln(`v')
}
regress lhrwage loutphr t
pex ex11_7_levels
regress D.lhrwage D.loutphr
pex ex11_7

* Example 11.8: fertility equation with the lagged dependent variable
bcuse fertil3, clear nodesc
tsset year
regress D.gfr D.pe LD.pe L2D.pe LD.gfr
pex ex11_8

parity_close
