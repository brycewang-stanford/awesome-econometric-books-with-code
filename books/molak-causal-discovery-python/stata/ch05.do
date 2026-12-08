* Molak, Causal Inference and Discovery in Python, Chapter 5 (ch05.do).
clear all
do cd_setup.do
parity_open ch05

foreach k in chain fork collider {
    import delimited using "$sim/ch05_`k'.csv", clear asdouble
    regress c a b
    if "`k'" == "chain"    pex ex5_1
    if "`k'" == "fork"     pex ex5_2
    if "`k'" == "collider" pex ex5_3
}

parity_close
