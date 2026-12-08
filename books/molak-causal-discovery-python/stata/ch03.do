* Molak, Causal Inference and Discovery in Python, Chapter 3 (ch03.do).
clear all
do cd_setup.do
parity_open ch03

* 3.1-3.2 regression and reverse regression
import delimited using "$sim/ch03_lin.csv", clear asdouble
regress y x
pex ex3_1
regress x y
pex ex3_2

* 3.3 confounder and collider
import delimited using "$sim/ch03_collider.csv", clear asdouble
regress y x
pex ex3_3a
regress y x a
pex ex3_3b
regress y x b
pnum ex3_3c x _b[x] b _b[b]
regress y x a b
pnum ex3_3d x _b[x] b _b[b]

* 3.4 squared term (exact fit)
import delimited using "$sim/ch03_square.csv", clear asdouble
regress y x x2 a
pnum ex3_4 x _b[x] x2 _b[x2] a _b[a]

parity_close
