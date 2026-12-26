* Chapter 7. Blocked and Cluster-Randomized Experiments, and Power
* https://brycewang-stanford.github.io/statspai-book/chapters/07-cluster-block-power.html
* Run from the book's folder.
cd data/ch07

* --- Power ---
* power for 20 + 20 villages of 25
power twomeans 0 0.25, cluster k1(20) k2(20) m1(25) m2(25) rho(0.1)

* minimum detectable effect at 80% power
power twomeans 0, cluster k1(20) k2(20) m1(25) m2(25) rho(0.1) power(0.8)

* villages needed
power twomeans 0 0.25, cluster m1(25) m2(25) rho(0.1) power(0.8)

* --- The intraclass correlation ---
use trial07, clear
loneway y cluster_id

* --- Analysing the trial ---
regress y treatment, vce(hc2)
regress y treatment, vce(cluster cluster_id)

* --- Few clusters ---
use small07, clear
regress y treatment, vce(cluster cluster_id)

* community command: ssc install boottest
boottest treatment, reps(9999) seed(2026)

* community command: ssc install ritest
ritest treatment _b[treatment], cluster(cluster_id) reps(10000) seed(2026): ///
    regress y treatment

* --- Matched pairs ---
* Stata: one row per pair, then a paired t test
use paired07, clear
collapse (mean) y, by(pair village treatment)
drop village
reshape wide y, i(pair) j(treatment)
ttest y1 == y0
