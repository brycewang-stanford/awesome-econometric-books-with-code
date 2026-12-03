* Facure, Chapter 15 -- Synthetic Control (ch15.do).
* synth divides each predictor by its standard deviation across units before
* it applies V; customV() = those variances gives the book's plain least
* squares. e(W_weights) is rounded to three decimals: the synthetic series
* are built from the rounded weights (the Python script does the same).
clear all
do fb_setup.do
parity_open ch15

fbcsv smoking.csv
keep state year cigsale retprice
xtset state year
local preds
local v
foreach var in cigsale retprice {
    forvalues y = 1970/1988 {
        quietly summarize `var' if year == `y'
        local preds `preds' `var'(`y')
        local v `v' `=r(Var)'
    }
}
frame put state year cigsale, into(wide)
frame wide: reshape wide cigsale, i(year) j(state)

forvalues s = 1/39 {
    quietly synth cigsale `preds', trunit(`s') trperiod(1989) customV(`v')
    matrix W = e(W_weights)
    if `s' == 3 {
        local rmspe = e(RMSPE)[1,1]
        local out
        forvalues r = 1/38 {
            if W[`r',2] > 0 local out `out' w`=W[`r',1]' `=W[`r',2]'
        }
        pnum ex15_1 `out'
        psc ex15_1_rmspe `rmspe'
    }
    frame wide {
        quietly gen double syn = 0
        forvalues r = 1/38 {
            local u = W[`r',1]
            local wt = W[`r',2]
            if `wt' > 0 quietly replace syn = syn + `wt'*cigsale`u'
        }
        quietly gen double gap`s' = cigsale`s' - syn
        drop syn
    }
}

frame wide {
    sort year
    local out
    forvalues i = 1/`=_N' {
        local out `out' gap`=year[`i']' `=gap3[`i']'
    }
    pnum ex15_2 `out'
    * pre-1989 mean squared gap of each state; effects in 2000 of the states below 80
    local calif = gap3[_N]
    local n = 0
    local below = 0
    local eff
    forvalues s = 1/39 {
        quietly summarize gap`s' if year <= 1988
        quietly gen double sq = gap`s'^2 if year <= 1988
        quietly summarize sq
        local mse = r(mean)
        drop sq
        if `mse' < 80 {
            local e = gap`s'[_N]
            local eff `eff' s`s' `e'
            local ++n
            if `e' < `calif' local ++below
        }
    }
    pnum ex15_3 calif_effect_2000 `calif' n_kept `n' p_value `below'/`n'
    pnum ex15_3_effects `eff'
}

parity_close
