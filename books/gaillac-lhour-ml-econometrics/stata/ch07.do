* Gaillac and L'Hour, Chapter 7 -- crime in North Carolina: within 2SLS, and the
* post-lasso IV with selection of controls and instruments on county-demeaned
* data (written by ch07_extensions.py).
clear
do gl_setup.do
parity_open ch07

import delimited using "$gl/crime.csv", clear asdouble
xtset county year
global cont lprbarr lprbconv lprbpris lavgsen ldensity lwcon lwtuc lwtrd lwfir lwser ///
    lwmfg lwfed lwsta lwloc lpctymle lpctmin
xtivreg lcrmrte $cont (lpolpc = ltaxpc lmix), fe
pone ex7_1_within lpolpc

import delimited using "$gl/sim/ch07_crime_demeaned.csv", clear asdouble
ivlasso lcrmrte (x1-x288) (lpolpc = z1-z98), robust post(plasso)
* the lasso of lpolpc on (x, z) keeps no instrument: lpolpc is unidentified
local kept `e(xzselected_dend)'
local cons _cons
local kept : list kept - cons
local nz = e(zselected_ct)
local nk : word count `kept'
local nx = `nk' - `nz'
pnum ex7_1_first_step instruments `nz' controls `nx'

parity_close
