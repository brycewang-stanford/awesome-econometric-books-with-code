* Wooldridge, Introductory Econometrics (7e), Chapter 10 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch10.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch10

* Example 10.1: static Phillips curve
bcuse phillips, clear nodesc
regress inf unem if year <= 1996
pex ex10_1

* Example 10.2: inflation, deficits and interest rates
bcuse intdef, clear nodesc
regress i3 inf def
pex ex10_2

* Example 10.3: Puerto Rican employment and the minimum wage
bcuse prminwge, clear nodesc
* Recompute the stored float logs in double precision from the levels, as
* np.log() does in the Python script.
foreach v in prepop mincov usgnp {
    recast double l`v'
    replace l`v' = ln(`v')
}
regress lprepop lmincov lusgnp
pex ex10_3

* Example 10.9: with a linear trend
regress lprepop lmincov lusgnp t
pex ex10_9

* Example 10.4: fertility and the personal exemption
bcuse fertil3, clear nodesc
tsset year
regress gfr pe ww2 pill
pex ex10_4_static
regress gfr pe L.pe L2.pe ww2 pill
pex ex10_4
test pe L.pe L2.pe
psc ex10_4_f_all r(F)
test L.pe L2.pe
psc ex10_4_f_lags r(F)
lincom pe + L.pe + L2.pe
psc ex10_4_lrp r(estimate)
psc ex10_4_lrp_se r(se)

* Example 10.8: fertility with linear and quadratic trends
regress gfr pe ww2 pill t
pex ex10_8
regress gfr pe ww2 pill t tsq
pex ex10_8_quad

* Example 10.5: antidumping filings and chemical imports
bcuse barium, clear nodesc
foreach v in chnimp chempi gas rtwex {
    recast double l`v'
    replace l`v' = ln(`v')
}
regress lchnimp lchempi lgas lrtwex befile6 affile6 afdec6
pex ex10_5

* Example 10.11: with monthly dummies
regress lchnimp lchempi lgas lrtwex befile6 affile6 afdec6 feb-dec
pex ex10_11
test feb mar apr may jun jul aug sep oct nov dec
psc ex10_11_f r(F)

* Example 10.6: election outcomes and economic performance
bcuse fair, clear nodesc
regress demvote partyWH incum c.partyWH#c.gnews c.partyWH#c.inf if year <= 1992
pex ex10_6

* Example 10.7: housing investment and prices
bcuse hseinv, clear nodesc
foreach v in invpc price {
    recast double l`v'
    replace l`v' = ln(`v')
}
regress linvpc lprice
pex ex10_7
regress linvpc lprice t
pex ex10_7_trend

* Example 10.10: R-squared after detrending
regress linvpc t
predict double linvpc_dt, residuals
regress linvpc_dt lprice t
pex ex10_10
psc ex10_10_r2 e(r2)

parity_close
