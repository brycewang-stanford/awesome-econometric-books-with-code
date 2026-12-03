* Becketti, Introduction to Time Series Using Stata (rev. ed.), Chapter 2 --
* juststata-4.do (statistics on the World Bank data).
clear all
do bk_setup.do
parity_open ch02

use "$ITSUS_DATA/wbdata", clear
generate int inccat = recode(gnppcap, 0, 100, 1000, 10000, 25000, 50000, 75000)
levelsof inccat, local(cats)
foreach c of local cats {
    quietly count if inccat == `c'
    pnum sec2_1_inccat c`c' r(N)
}
generate int girlcat = 10 * int(girlstoboys/10)
tabulate girlcat inccat, nofreq cell chi2
pnum sec2_1_chi2 chi2 r(chi2) df (r(r)-1)*(r(c)-1) p r(p)
preserve
keep if year==2007
psum sec2_1_girls2007 girlstoboys
restore
correlate gnppcap girlstoboys co2pcap
matrix C = r(C)
pnum sec2_1_corr r12 C[2,1] r13 C[3,1] r23 C[3,2]
levelsof year, local(years)
foreach y of local years {
    quietly summarize gnppcap if year == `y'
    pnum sec2_1_table n`y' r(N)
    if r(N) > 0 pnum sec2_1_table mean`y' r(mean)
    quietly summarize co2pcap if year == `y'
    if r(N) > 0 pnum sec2_1_table max`y' r(max)
    quietly summarize girlstoboys if year == `y'
    if r(N) > 1 pnum sec2_1_table sd`y' r(sd)
}

keep if year==2008
regress co2pcap gnppcap
pex sec2_2_ols1
regress co2pcap gnppcap kgpcap
pex sec2_2_ols2
drop if co2pcap==. | gnppcap==. | kgpcap==.
nl (co2pcap = {b0} + {b1}*gnppcap + {b2}*kgpcap)
pall sec2_2_nl1
nl (co2pcap = {b0} + {b1}*gnppcap + {b1}*kgpcap)
pall sec2_2_nl2
quietly regress co2pcap gnppcap kgpcap
test kgpcap
pnum sec2_2_test_k F r(F) df1 r(df) df2 r(df_r) p r(p)
test gnppcap, accumulate
pnum sec2_2_test_acc F r(F) df1 r(df) df2 r(df_r) p r(p)
testparm kgpcap gnppcap
test kgpcap = 0.00165
pnum sec2_2_test_val F r(F) df1 r(df) df2 r(df_r) p r(p)
test kgpcap = gnppcap
pnum sec2_2_test_eq F r(F) df1 r(df) df2 r(df_r) p r(p)
nlcom _b[kgpcap]*_b[gnppcap]
pnl sec2_2_nlcom
estat ic
matrix S = r(S)
pnum sec2_2_ic ll S[1,3] aic S[1,5] bic S[1,6]
quietly regress co2pcap gnppcap kgpcap
estimates store big
quietly regress co2pcap gnppcap
estimates store little
lrtest big little
pnum sec2_2_lrtest chi2 r(chi2) df r(df) p r(p)

parity_close
