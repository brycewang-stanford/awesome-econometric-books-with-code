* Chapter 22. Panel Data and Fixed Effects
* https://brycewang-stanford.github.io/statspai-book/chapters/22-panel-data.html
* Run from the book's folder.
cd data/ch22

* --- A real panel: 257 providers, four sessions each ---
use sasp22, clear
xtset id session
xtsum lnw unsafe schooling

* --- Workers, firms and years ---
use jobs22, clear
reghdfe lwage training, absorb(worker firm year) vce(cluster worker)

use sasp22, clear
xtset id session
xtreg lnw unsafe llength reg, fe vce(cluster id)

* --- The Hausman test ---
use sasp22, clear
xtset id session
quietly xtreg lnw unsafe llength reg, fe
estimates store fe
quietly xtreg lnw unsafe llength reg, re
estimates store re
display "theta = " e(theta) ",  sigma_u = " e(sigma_u) ",  sigma_e = " e(sigma_e)
hausman fe re

* --- Asking the agent, and where agents go wrong: fixed effects that absorb the treatment ---
use castle22, clear
generate byte ever = !missing(effyear)
regress l_homicide ever i.sid, notable
display "ever = " _b[ever] ",  se = " _se[ever] ",  t = " _b[ever]/_se[ever]
