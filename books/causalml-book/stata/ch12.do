* Chernozhukov et al., Applied Causal Inference Powered by ML and AI --
* module T, difference in differences with the minimum wage (ch12.do).
* Run ch12_did_minimum_wage.py first: it writes one file per year with the
* change in log teen employment (dy), the treatment, the controls (x*), the
* expanded controls (e*) and the stratified fold labels.
clear all
do cml_setup.do
parity_open ch12

capture program drop dratt
program define dratt
    * dratt <id> <none|basic|expansion>: cross-fitted doubly robust ATT
    args id kind
    local X = cond("`kind'" == "expansion", "e*", "x*")
    capture drop yh dh ph p
    quietly gen double yh = .
    quietly gen double dh = .
    quietly gen double ph = .
    forvalues k = 1/5 {
        quietly summarize treated if fold != `k'
        quietly replace ph = r(mean) if fold == `k'
        if "`kind'" == "none" {
            quietly replace dh = r(mean) if fold == `k'
            quietly summarize dy if fold != `k' & treated == 0
            quietly replace yh = r(mean) if fold == `k'
        }
        else {
            quietly regress dy `X' if fold != `k' & treated == 0
            quietly predict double p if fold == `k'
            quietly replace yh = p if fold == `k'
            drop p
            quietly logit treated `X' if fold != `k'
            quietly predict double p if fold == `k', pr
            quietly replace dh = p if fold == `k'
            drop p
        }
    }
    quietly replace dh = min(max(dh, 0.01), 0.99)
    tempvar phi w e
    quietly gen double `phi' = ((treated - dh)/(ph*(1 - dh)))*(dy - yh)
    quietly gen double `w' = treated/ph
    quietly summarize `phi'
    local m1 = r(mean)
    quietly summarize `w'
    local m2 = r(mean)
    local att = `m1'/`m2'
    quietly gen double `e' = ((`phi' - `att'*`w')/`m2')^2
    quietly summarize `e'
    local se = sqrt(r(mean)/r(N))
    quietly replace `e' = (dy - yh)^2 if treated == 0
    quietly summarize `e' if treated == 0
    local ry = sqrt(r(mean))
    quietly replace `e' = (treated - dh)^2
    quietly summarize `e'
    pest `id' `att' `se' rmse_y `ry' rmse_d sqrt(r(mean))
end

foreach year in 2002 2004 2005 2006 2007 {
    import delimited using "$sim/ch12_did_`year'.csv", clear asdouble
    foreach kind in none basic expansion {
        dratt sec12_`year'_`kind' `kind'
    }
}

parity_close
