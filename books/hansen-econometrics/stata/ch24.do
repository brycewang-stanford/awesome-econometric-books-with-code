* Hansen, Econometrics, Chapter 24: quantile regression -- Stata reference
* run of chapter24.do (the cluster bootstrap is not exported).
clear all
do hansen_setup.do
parity_open ch24

use "$h/DDK2011", clear
egen testscore = std(totalscore)
foreach q in 1 3 5 7 9 {
    qreg testscore tracking, quantile(.`q')
    pex sec24_10_q`q'
}

parity_close
