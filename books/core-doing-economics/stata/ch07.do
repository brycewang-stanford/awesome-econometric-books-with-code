* CORE Doing Economics, Project 7 -- supply and demand (ch07.do).
clear all
do ce_setup.do
parity_open ch07

* columns: A year, B log q (crop), C log h (harvest), D log p (price)
import excel using "$ce/Project-7-datafile.xlsx", sheet("Sheet1") cellrange(A2) clear
gen double p = exp(D)
gen double q = exp(B)
gen double h = exp(C)
foreach v in p q h {
    summarize `v'
    pnum sec7_1_levels N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}

parity_close
