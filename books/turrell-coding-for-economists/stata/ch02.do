* Coding for Economists -- statistics (ch02.do).
clear all
do tc_setup.do
parity_open ch02

* summary statistics
clear
set obs 100
gen v = _n - 1
* NumPy's linear interpolation: x[h] + (h - floor(h)) (x[h+1] - x[h]), h = (n - 1) p
sort v
local h = (_N - 1)*0.25
local lo = floor(`h')
pnum sec2_1_quantile _scalar v[`lo'+1]+(`h'-`lo')*(v[`lo'+2]-v[`lo'+1])
* (pnum writes term _scalar so compare.py reads it as a scalar)

matrix M = J(3, 1, .)
forvalues i = 0/2 {
    clear
    set obs 6
    gen a = `i' + _n - 1
    quietly summarize a
    gen d4 = (a - r(mean))^4
    quietly summarize d4
    matrix M[`i'+1, 1] = r(mean)
}
pmat sec2_1_moment M row

clear
input double r1 r2
0 2
1 1
2 0
end
quietly correlate r1 r2, covariance
matrix C = r(C)
pmat sec2_1_cov C c

* t tests
clear
input double x
8.5
5.4
6.8
9.6
4.2
7.2
8.8
8.1
end
tempfile x8
save `x8'
ttest x == 8
pt1 sec2_2_ttest
ttest x == 0
pt1 sec2_4_ttest0
regress x
pex sec2_4_ols

import delimited using "$tc/stat_draws.csv", varnames(1) asdouble clear
keep if block == "extra"
keep x
append using `x8'
ttest x == 8
pt1 sec2_3_ttest_more

clear
input double pre post
5.5 6.4
2.4 3.4
6.8 6.4
9.6 11.0
4.2 4.8
5.9 6.2
end
ttest pre == post
ptt sec2_5_paired

* Pearson correlation
import delimited using "$tc/stat_draws.csv", varnames(1) asdouble clear
preserve
keep if block == "pearson"
quietly correlate x y
local r = r(rho)
local n = r(N)
pnum sec2_6_pearson r `r' p 2*ttail(`n'-2,abs(`r')*sqrt((`n'-2)/(1-`r'^2)))
restore

* Welch t test
preserve
keep if inlist(block, "welch_x", "welch_y")
gen g = cond(block == "welch_x", 1, 2)
ttest x, by(g) unequal
ptt sec2_7_welch
restore

* Mann-Whitney (rank-sum)
preserve
keep if block == "mwu"
keep i x y
rename (x y) (v1 v2)
reshape long v, i(i) j(g)
ranksum v, by(g)
pnum sec2_13_mwu z r(z) p 2*normal(-abs(r(z))) p_greater normal(-r(z))
restore

* Spearman
preserve
keep if block == "spearman"
spearman x y
pnum sec2_14_spearman spearman r(rho) p r(p)
restore

* Shapiro-Wilk
preserve
keep if block == "normal"
swilk x
pnum sec2_17_shapiro W r(W) z r(z) p r(p)
restore

* one-way ANOVA and pairwise paired t tests (mixed_anova data)
import delimited using "$tc/mixed_anova.csv", varnames(1) asdouble clear
encode group, gen(g)
oneway scores g
pnum sec2_8_anova F r(F) p Ftail(r(df_m),r(df_r),r(F))

keep scores time subject
reshape wide scores, i(subject) j(time) string
matrix T = J(3, 3, .)
local k = 0
foreach pair in "August January" "August June" "January June" {
    local ++k
    local a : word 1 of `pair'
    local b : word 2 of `pair'
    quietly ttest scores`a' == scores`b'
    matrix T[`k', 1] = r(t)
    matrix T[`k', 2] = r(p)
}
* Benjamini-Hochberg: p_(i) -> min over j >= i of min(1, m p_(j) / j)
mata:
T = st_matrix("T")
p = T[., 2]
m = rows(p)
o = order(p, 1)
ps = p[o]
adj = ps :* m :/ (1::m)
for (i = m - 1; i >= 1; i--) adj[i] = min((adj[i], adj[i+1]))
adj = rowmin((adj, J(m, 1, 1)))
out = J(m, 1, .)
out[o] = adj
T[., 3] = out
st_matrix("T", T)
// Bonferroni: min(1, m p); Holm: step-down max over i <= j of min(1, (m - i + 1) p_(i))
bon = rowmin((p * m, J(m, 1, 1)))
h = ps :* (m :- (1::m) :+ 1)
for (i = 2; i <= m; i++) h[i] = max((h[i], h[i-1]))
h = rowmin((h, J(m, 1, 1)))
hol = J(m, 1, .)
hol[o] = h
st_matrix("A", (bon, hol, out))
end
pmat sec2_9_pairwise T v
pmat sec2_9_padjust A v

* ANCOVA
import delimited using "$tc/ancova.csv", varnames(1) asdouble clear
encode method, gen(m)
regress scores i.m income
testparm i.m
scalar Fm = r(F)
scalar pm = r(p)
test income
pnum sec2_10_ancova F_method Fm p_method pm F_income r(F) p_income r(p)

* sktest (D'Agostino skewness/kurtosis with Royston's adjustment)
sktest scores income bmi
matrix S = r(Utest)
matrix S = S[1..3, 1..4]
pmat sec2_18_normal S v

* power of a one-sided two-sample t test, d = -0.25, n = 51, 101, ..., 451 per group
matrix W = J(9, 1, .)
local k = 0
forvalues n = 51(50)451 {
    local ++k
    quietly power twomeans 0 -0.25, sd(1) n1(`n') n2(`n') onesided
    matrix W[`k', 1] = r(power)
}
pmat sec2_11_power W n

* Wilcoxon signed-rank
clear
input double x y
20 38
22 37
19 33
20 29
22 14
18 12
24 20
20 22
19 17
24 25
26 26
13 16
end
signrank x = y
pnum sec2_12_wilcoxon z r(z) p 2*normal(-abs(r(z)))

* Kruskal-Wallis
import delimited using "$tc/anova.csv", varnames(1) asdouble clear
rename (haircolor painthreshold) (hair pain)
kwallis pain, by(hair)
pnum sec2_15_kruskal chi2 r(chi2_adj) p chi2tail(r(df),r(chi2_adj))

* chi-squared test of independence
import delimited using "$tc/chi2_independence.csv", varnames(1) asdouble clear encoding("utf-8")
capture rename ïage age
tabulate sex target, chi2 lrchi2
pnum sec2_16_chi2 chi2 r(chi2) p r(p) chi2_lr r(chi2_lr)

parity_close
