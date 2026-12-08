* Thompson, Bayesian Analysis with Stata, Chapter 8 (ch08.do).
clear all
do bas_setup.do
parity_open ch08

import delimited using "$csv/dudongs.csv", clear asdouble
rename y Y
nl (Y = {a} - {b}*{g}^x), initial(a 1 b 1 g 0.9)
pnum sec8_3_nls a _b[/a] b _b[/b] g _b[/g] se_a _se[/a] se_b _se[/b] se_g _se[/g]
pnum sec8_3_rss rss e(rss)

parity_close
