* Baltagi, Chapter 7: simultaneous equations (crime data, Cornwell-Rupert wages).
clear all
do bal_setup.do
parity_open ch07

* Tables 7.1-7.3: Cornwell and Trumbull's crime equation
import delimited using "$csv/crime.csv", clear asdouble
xtset county year
local x lprbconv lprbpris lavgsen ldensity lwcon lwtuc lwtrd lwfir lwser lwmfg lwfed lwsta lwloc lpctymle lpctmin west central urban d82 d83 d84 d85 d86 d87
quietly xtivreg lcrmrte `x' (lprbarr lpolpc = ltaxpc lmix), fe
pex ex7_1_fe2sls
quietly xtivreg lcrmrte `x' (lprbarr lpolpc = ltaxpc lmix), be
pex ex7_1_be2sls
quietly xtivreg lcrmrte `x' (lprbarr lpolpc = ltaxpc lmix), ec2sls
pex ex7_2
quietly xtivreg lcrmrte `x' (lprbarr lpolpc = ltaxpc lmix), re
pex ex7_3

* Tables 7.5-7.7: Mincer wage equation (Cornwell and Rupert)
import delimited using "$csv/wages.csv", clear asdouble
xtset id year
local w occ south smsa ind exper exp2 wks ms union fem blk ed
quietly xtreg lwage `w', re
pex ex7_5_gls
quietly xtreg lwage `w', fe
pex ex7_5_within
quietly xthtaylor lwage `w', endog(exper exp2 wks ms union ed)
pex ex7_6
quietly xthtaylor lwage `w', endog(exper exp2 wks ms union ed) amacurdy
pex ex7_7

parity_close
