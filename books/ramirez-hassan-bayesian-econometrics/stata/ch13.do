* Ramirez-Hassan, Introduction to Bayesian Econometrics, Chapter 13 (ch13.do).
clear all
do bh_setup.do
parity_open ch13
local ctrl age inc fsize educ marr twoearn db pira hown

* 13.3 conditional independence
import delimited using "$app/401k.csv", clear asdouble case(preserve)
regress net_tfa e401 `ctrl'
pex ex13_3_ols
bayes, gibbs prior({net_tfa:}, normal(0, 1e12)) prior({sigma2}, igamma(0.0005, 0.0005)) mcmcsize(10000) burnin(2000) rseed(10101): regress net_tfa e401 `ctrl'
pmcmc ex13_3

* 13.4 IV, outcome in thousands
gen double y = net_tfa/1000
ivregress 2sls y `ctrl' (p401 = e401), small
pex ex13_4_2sls
* bayesmh (mvnormal likelihood) mixes too slowly here (efficiency 0.003), so the
* book's Gibbs sampler for the IV model (the two equations as a SUR system) is
* written in Mata (bh_gibbs.do): coefficients ~ N(0, 1e5 I), Sigma ~ IW(3, 3000 I),
* 10,000 draws after 2,000.
do bh_gibbs.do
set seed 10101
gen double one = 1
mata: surgibbs(("y", "p401"), ("p401 `ctrl' one", "e401 `ctrl' one"), 1e5, 3, 3000, 10000, 2000)
matrix GB = GB[1, 1..11]
matrix GSE = GSE[1, 1..11]
gwrite ex13_4 p401 `ctrl' _cons

* 13.9 median regression
qreg y p401 `ctrl', quantile(.5)
pex ex13_9_qr

* 13.7 Heckman selection (simulated)
import delimited using "$sim/heckman.csv", clear asdouble
heckman y x1 w1, select(s = z1 w1)
pex ex13_7_out, eq(y)
pex ex13_7_sel, eq(s)
file write pfile "ex13_7_aux,athrho_e," %21.0g (_b[/athrho]) "," %21.0g (_se[/athrho]) _n
file write pfile "ex13_7_aux,lnsigma_e," %21.0g (_b[/lnsigma]) "," %21.0g (_se[/lnsigma]) _n

parity_close
