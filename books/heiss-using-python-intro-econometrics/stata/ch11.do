* Heiss and Brunner, Using Python for Introductory Econometrics, Chapter 11 --
* Stata reference run (ch11.do).
clear all
do hp_setup.do
parity_open ch11

use "$hd/nyse.dta", clear
tsset t
regress return L.return
pex ex11_4_m1
regress return L.return L2.return
pex ex11_4_m2
regress return L.return L2.return L3.return
pex ex11_4_m3

use "$hd/fertil3.dta", clear
tsset year
regress D.gfr D.pe
pex ex11_6_m1
regress D.gfr D.pe LD.pe L2D.pe
pex ex11_6_m2

parity_close
