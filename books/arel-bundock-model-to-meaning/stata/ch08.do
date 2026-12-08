* Arel-Bundock, Model to Meaning (2026), Chapter 8 -- Stata reference run.
* G-computation with margins after a fully interacted linear model (lottery).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
parity_open ch08

m2muse lottery
keep if win_big == 1 | win == 0
regress earnings_post_avg i.win_big##c.(tickets man work age education college year ///
    earnings_pre_1 earnings_pre_2 earnings_pre_3)
pex sec8_1_3_lm
estimates store m

* 8.1.4 the sixth unit with win_big set to 0 and to 1
margins in 6, at(win_big = (0 1)) post
prow sec8_1_4_unit6 r1 _b[1._at] _se[1._at]
prow sec8_1_4_unit6 r2 _b[2._at] _se[2._at]
estimates restore m
margins win_big, post
pnum sec8_1_4_means p0 _b[0.win_big] p1 _b[1.win_big]
pex sec8_1_4_avg
estimates restore m

* 8.1.5 ATE, ATT, ATU
margins, dydx(win_big)
prow sec8_1_5_ate r1 r(b)[1,2] sqrt(r(V)[2,2])
margins if win_big == 1, dydx(win_big)
prow sec8_1_5_att r1 r(b)[1,2] sqrt(r(V)[2,2])
margins if win_big == 0, dydx(win_big)
prow sec8_1_5_atu r1 r(b)[1,2] sqrt(r(V)[2,2])

* 8.2 CATE by work
margins, dydx(win_big) over(work) post
pex sec8_2_cate, eq(1.win_big)

parity_close
