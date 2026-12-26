* Chapter 26. Time-Varying Treatments and G-Methods
* https://brycewang-stanford.github.io/statspai-book/chapters/26-g-methods.html
* Run from the book's folder.
cd data/ch26

* --- Stabilized weights and sp.msm ---
use gm_long, clear
bysort id (visit): generate byte A_lag = cond(_n == 1, 0, A[_n-1])
quietly logit A A_lag L
predict double p_den, pr
quietly logit A A_lag
predict double p_num, pr
generate double ratio = cond(A == 1, p_num / p_den, (1 - p_num) / (1 - p_den))
bysort id (visit): generate double sw = exp(sum(ln(ratio)))
bysort id (visit): generate byte cumA = sum(A)
tabstat sw, by(visit) statistics(mean min max) format(%9.3f)
regress Y cumA [pweight = sw] if visit == 3, vce(cluster id)
