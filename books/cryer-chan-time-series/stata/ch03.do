* Cryer and Chan (2nd ed.), Chapter 3 -- Trends (ch03.do).
clear all
do tsa_setup.do
parity_open ch03

* Exhibit 3.1 -- linear trend of the random walk
tsaload rwalk
regress rwalk t
pex ex3_1_rwalk
predict double r1, rstudent
pacf ex3_17_rstud_acf r1 17

* Exhibits 3.3-3.4 -- seasonal means
tsaload tempdub
generate month = mod(t - 1, 12) + 1
regress tempdub ibn.month, noconstant
pex ex3_3_month
regress tempdub i.month
pex ex3_4_month
predict double r3, rstudent
pacf ex3_12_rstud_acf r3 21

* Exhibit 3.5 -- cosine trend: harmonic() uses R's time (1964, 1964 + 1/12, ...)
generate double c1 = cos(2 * _pi * time)
generate double s1 = sin(2 * _pi * time)
regress tempdub c1 s1
pex ex3_5_cos

parity_close
