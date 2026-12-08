* Cryer and Chan (2nd ed.), Chapter 9 -- Forecasting (ch09.do).
clear all
do tsa_setup.do
parity_open ch09

* Exhibits 9.1, 9.3 -- color AR(1), 12 months ahead
tsaload color
tsappend, add(12)
arima color, ar(1) $tight
pfc ex9_1_color_fc color 36 12

* Exhibit 9.2 -- harmonics with white-noise errors, 24 months ahead
tsaload tempdub
tsappend, add(24)
replace time = 1976 + (t - 145) / 12 if t > 144
generate double c1 = cos(2 * _pi * time)
generate double s1 = sin(2 * _pi * time)
arima tempdub c1 s1, $tight
parima ex9_2_tempdub
pfc ex9_2_tempdub_fc tempdub 145 24

* Exhibit 9.4 -- sqrt(hare) AR(3), 25 years ahead
tsaload hare
generate double sh = sqrt(hare)
tsappend, add(25)
arima sh, ar(1/3) $tight
pfc ex9_4_hare_fc sh 32 25

parity_close
