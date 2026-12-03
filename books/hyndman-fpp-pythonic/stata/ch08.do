* FPP, the Pythonic Way -- Chapter 8, exponential smoothing (ch08.do).
* Run ch08_exponential_smoothing.py first (it writes the series to the cache).
* Stata has no ETS: pets.ado maximises the ETS likelihood in Mata.
clear all
do fp_setup.do
parity_open ch08

fpload ch08_algeria
pets sec8_1_algeria_ses, var(y) error(A) trend(N) season(N) h(5)

fpload ch08_population
pets sec8_2_pop_holt, var(y) error(A) trend(A) season(N) h(10)
pets sec8_2_pop_damped, var(y) error(A) trend(Ad) season(N) phi(0.9) h(15)

fpload ch08_www
pets sec8_2_www_damped, var(y) error(A) trend(Ad) season(N) h(10)

fpload ch08_holidays
pets sec8_3_holidays_aaa, var(y) error(A) trend(A) season(A) m(4) h(12)
pets sec8_3_holidays_mam, var(y) error(M) trend(A) season(M) m(4) h(12)
pets sec8_6_holidays_mnm, var(y) error(M) trend(N) season(M) m(4) h(8)

parity_close
