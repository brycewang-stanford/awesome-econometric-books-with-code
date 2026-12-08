* Targeted Learning in R (tlverse handbook), Chapter 8: a parametric optimal rule (added example).
do tl_setup.do
parity_open ch08
import delimited using "$tl/data_bin.csv", clear asdouble varnames(1) case(preserve)
foreach w in W1 W2 W3 {
    gen double A`w' = A * `w'
}
quietly logit Y A W1 W2 W3 AW1 AW2 AW3
preserve
replace A = 1
foreach w in W1 W2 W3 {
    replace A`w' = `w'
}
predict double Q1, pr
replace A = 0
foreach w in W1 W2 W3 {
    replace A`w' = 0
}
predict double Q0, pr
keep Q1 Q0
tempfile q
save `q'
restore
merge 1:1 _n using `q', nogenerate
quietly logit A W1 W2 W3
predict double g, pr
gen double G1 = Q1 + A * (Y - Q1) / g
gen double G0 = Q0 + (1 - A) * (Y - Q0) / (1 - g)
gen double rule = Q1 - Q0 > 0
gen double gain = rule * (G1 - G0)
gen double vd = G0 + gain
gen double te = G1 - G0
foreach v in rule vd gain te {
    quietly summarize `v'
    local m_`v' = r(mean)
}
pnum ex8_1 share_treated `m_rule' value `m_vd' gain_vs_none `m_gain' ate `m_te'
parity_close
