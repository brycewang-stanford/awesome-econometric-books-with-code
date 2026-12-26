* Chapter 24. Staggered Adoption and Event Studies
* https://brycewang-stanford.github.io/statspai-book/chapters/24-staggered-did.html
* Run from the book's folder.
cd data/ch24

* --- Sun and Abraham: the same effects from one regression ---
use castle24, clear
xtset sid year
bacondecomp l_homicide treated, nograph
quietly csdid l_homicide, ivar(sid) time(year) gvar(g) long2
estat simple
estat event, window(0 5)

generate byte never = g == 0
generate rel = year - g if g > 0
forvalues k = 9(-1)2 {
    generate byte lead`k' = rel == -`k'
}
forvalues k = 0/5 {
    generate byte lag`k' = rel == `k'
}
quietly eventstudyinteract l_homicide lead* lag*, cohort(effyear) control_cohort(never) ///
    absorb(i.sid i.year) vce(cluster sid)
matrix list e(b_iw)
did_multiplegt_dyn l_homicide sid year treated, effects(5) placebo(4) cluster(sid) graph_off

* --- How wrong could parallel trends be? sp.honest_did ---
quietly csdid l_homicide, ivar(sid) time(year) gvar(g) long2
quietly csdid_estat event, window(-4 4) estore(cs)
estimates restore cs
honestdid, pre(3/6) post(7/11) mvec(0(0.25)1)
honestdid, pre(3/6) post(7/11) mvec(0(0.01)0.04) delta(sd)
