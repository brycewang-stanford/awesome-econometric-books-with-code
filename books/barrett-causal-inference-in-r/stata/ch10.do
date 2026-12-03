* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 10 --
* causal estimands (ch10.do). Reads the draws written by ch10_estimands.py.
clear all
do cir_setup.do
parity_open ch10

circsv ch10_ab100 sim
regress y x
pex ex10_1
circsv ch10_ab100000 sim
regress y x
pex ex10_2

circsv ch10_finite sim
probit x z
pex ex10_3
predict double ps, pr
gen double w = cond(x, 1/ps, 1/(1 - ps))
quietly summarize y [aweight = w] if x == 1
local m1 = r(mean)
quietly summarize y [aweight = w] if x == 0
pnum ex10_4 effect `=`m1' - r(mean)'

* the populations of the five estimands
sd 9
logit park_extra_magic_morning regular value park_close park_temperature_high
predict double ps, pr
local t park_extra_magic_morning
gen double h_ATE = 1
gen double h_ATT = ps
gen double h_ATC = 1 - ps
gen double h_ATM = min(ps, 1 - ps)
gen double h_ATO = ps*(1 - ps)
local j 4
foreach e in ATE ATT ATC ATM ATO {
    local ++j
    gen double w_`e' = cond(`t', h_`e'/ps, h_`e'/(1 - ps))
    gen double w2_`e' = w_`e'^2
    local out
    forvalues g = 0/1 {
        quietly summarize park_temperature_high [aweight = w_`e'] if `t' == `g'
        local out `out' temp`g' `r(mean)'
        quietly summarize park_close [aweight = w_`e'] if `t' == `g'
        local out `out' close`g' `r(mean)'
        quietly summarize value [aweight = w_`e'] if `t' == `g'
        local out `out' value`g' `r(mean)'
        quietly summarize w_`e' if `t' == `g'
        local s = r(sum)
        quietly summarize w2_`e' if `t' == `g'
        local out `out' ess`g' `=`s'^2/r(sum)'
    }
    pnum ex10_`j' `out'
}

* weights implied by regression adjustment (lmw): one set of slopes (URI)
regress `t' regular value park_close park_temperature_high
predict double r, residuals
quietly count if `t' == 1
local n1 = r(N)
quietly count if `t' == 0
local n0 = r(N)
quietly summarize r if `t' == 1
local s1 = r(sum)
quietly summarize r if `t' == 0
gen double iw = cond(`t', `n1'*r/`s1', `n0'*r/r(sum))
gen double iw2 = iw^2
quietly summarize iw2
local q = r(sum)
quietly summarize iw
pnum ex10_10 mean r(mean) sum r(sum) n r(N) ess `=r(sum)^2/`q'' min r(min) max r(max) ///
    w1 iw[1] w2 iw[2] w3 iw[3] w4 iw[4] w5 iw[5] w6 iw[6]

* with the exposure interacted (MRI), for the ATE
mata:
X = st_data(., "regular value park_close park_temperature_high")
t = st_data(., "park_extra_magic_morning")
xbar = mean(X)
w = J(rows(X), 1, .)
for (g = 0; g <= 1; g++) {
    k = selectindex(t :== g)
    Xg = X[k, .]
    mg = mean(Xg)
    Xc = Xg :- mg
    w[k] = rows(k) :* (1/rows(k) :+ Xc * invsym(Xc' * Xc) * (xbar - mg)')
}
st_store(., st_addvar("double", "mw"), w)
end
gen double mw2 = mw^2
quietly summarize mw2
local q = r(sum)
quietly summarize mw
pnum ex10_11 min r(min) sum r(sum) ess `=r(sum)^2/`q'' ///
    w1 mw[1] w2 mw[2] w3 mw[3] w4 mw[4] w5 mw[5] w6 mw[6]

parity_close
