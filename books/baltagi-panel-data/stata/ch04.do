* Baltagi, Chapter 4: tests of hypotheses with panel data (Grunfeld).
clear all
do bal_setup.do
parity_open ch04

import delimited using "$csv/grunfeld.csv", clear asdouble
xtset firm year

* Table 4.1: Chow test of poolability across firms
quietly regress invest value cap
local rrss = e(rss)
quietly regress invest c.value#i.firm c.cap#i.firm i.firm
local urss = e(rss)
psc ex4_1_chow ((`rrss' - `urss') / 27) / (`urss' / (200 - 30))

* Breusch-Pagan LM test (two-sided) and Honda's one-sided version
quietly xtreg invest value cap, re
quietly xttest0
psc ex4_2_bp r(lm)
psc ex4_2_honda sqrt(r(lm))

* Tables 4.4 and 4.5: Hausman tests
quietly xtreg invest value cap, fe
estimates store fe
quietly xtreg invest value cap, re
estimates store re
quietly xtreg invest value cap, be
estimates store be
quietly hausman fe re
psc ex4_4_hausman r(chi2)
quietly hausman be re
psc ex4_5_hausman r(chi2)

parity_close
