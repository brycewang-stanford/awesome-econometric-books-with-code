* Cryer and Chan (2nd ed.), Chapter 5 -- Models for nonstationary time series (ch05.do).
clear all
do tsa_setup.do
parity_open ch05

* Exhibit 5.11 -- Box-Cox profile likelihood of the electricity series (BoxCox.ar)
tsaload electricity
pboxcox ex5_11_boxcox electricity

parity_close
