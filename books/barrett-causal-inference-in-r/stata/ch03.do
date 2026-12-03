* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 3 --
* potential outcomes (ch03.do). The book's R assignments, typed in.
clear all
do cir_setup.do
parity_open ch03

capture program drop bymean
program define bymean
    * bymean <id> <name>=<value of exposure> ...: mean of observed_outcome
    gettoken id 0 : 0
    local out
    foreach pair of local 0 {
        gettoken name v : pair, parse("=")
        local v = substr("`v'", 2, .)
        quietly summarize observed_outcome if exposure == "`v'"
        local out `out' `name' `r(mean)'
    }
    pnum `id' `out'
end

input double(id y_chocolate y_vanilla y_vc) str20(e2 e3 e4 e5 e6u e7 p7 e8)
1  4 1 3  chocolate chocolate chocolate vanilla vanilla chocolate vanilla vanilla
2  4 3 5  chocolate chocolate chocolate vanilla vanilla vanilla chocolate vanilla
3  6 4 6  vanilla vanilla chocolate chocolate chocolate chocolate vanilla vanilla
4  5 5 7  chocolate vanilla vanilla chocolate chocolate vanilla vanilla vanilla
5  6 5 7  chocolate chocolate chocolate vanilla vanilla chocolate chocolate chocolate
6  5 6 8  vanilla chocolate vanilla chocolate spoiled chocolate chocolate chocolate
7  6 8 10 chocolate vanilla vanilla chocolate vanilla vanilla chocolate vanilla
8  7 6 8  chocolate chocolate chocolate vanilla vanilla vanilla vanilla vanilla
9  5 3 5  vanilla chocolate chocolate chocolate spoiled vanilla chocolate vanilla
10 6 5 7  chocolate chocolate chocolate vanilla vanilla vanilla chocolate vanilla
end
gen double causal_effect = y_chocolate - y_vanilla
quietly summarize y_chocolate
local a = r(mean)
quietly summarize y_vanilla
local b = r(mean)
quietly summarize causal_effect
pnum ex3_1 avg_chocolate `a' avg_vanilla `b' avg_causal_effect r(mean)

foreach k in 2 3 5 {
    gen exposure = e`k'
    gen double observed_outcome = cond(exposure == "chocolate", y_chocolate, y_vanilla)
    bymean ex3_`k' chocolate=chocolate vanilla=vanilla
    drop exposure observed_outcome
}

* positivity: counts by preference and flavour
gen byte prefer = y_chocolate > y_vanilla
quietly count if !prefer & e4 == "chocolate"
local a = r(N)
quietly count if !prefer & e4 == "vanilla"
local b = r(N)
quietly count if prefer & e4 == "chocolate"
local c = r(N)
quietly count if prefer & e4 == "vanilla"
pnum ex3_4 n_f_c `a' n_f_v `b' n_t_c `c' n_t_v r(N)

* poorly defined exposure: spoiled chocolate gives 0
gen exposure = cond(e6u == "vanilla", "vanilla", "chocolate")
gen double observed_outcome = cond(e6u == "vanilla", y_vanilla, cond(e6u == "chocolate", y_chocolate, 0))
quietly summarize observed_outcome if exposure == "chocolate"
local a = r(mean)
quietly summarize observed_outcome if exposure == "vanilla"
local b = r(mean)
quietly summarize observed_outcome if e6u == "chocolate"
local c = r(mean)
quietly summarize observed_outcome if e6u == "spoiled"
local d = r(mean)
quietly summarize observed_outcome if e6u == "vanilla"
pnum ex3_6 chocolate `a' vanilla `b' u_chocolate `c' u_spoiled `d' u_vanilla r(mean)
drop exposure observed_outcome

* interference
gen exposure = e7
gen double observed_outcome = cond(e7 == "chocolate", cond(p7 == "chocolate", y_chocolate, y_chocolate + 2), ///
    cond(p7 == "chocolate", y_vc, y_vanilla))
local out
foreach c in "chocolate chocolate cc" "chocolate vanilla cv" "vanilla chocolate vc" "vanilla vanilla vv" {
    tokenize `c'
    quietly summarize observed_outcome if e7 == "`1'" & p7 == "`2'"
    local out `out' `3' `r(mean)'
}
quietly summarize observed_outcome if e7 == "chocolate"
local a = r(mean)
quietly summarize observed_outcome if e7 == "vanilla"
pnum ex3_7 chocolate `a' vanilla r(mean) `out'
drop exposure observed_outcome

gen exposure = e8
gen double observed_outcome = cond(exposure == "chocolate", y_chocolate, y_vanilla)
bymean ex3_8 chocolate=chocolate vanilla=vanilla

parity_close
