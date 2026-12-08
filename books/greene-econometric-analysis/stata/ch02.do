* Greene, Econometric Analysis (8th ed.), Chapter 2 (ch02.do).
clear all
do gr_setup.do
parity_open ch02

* 2.1 Keynes's consumption function
grload F2.1
regress C X
pex sec2_1
regress C X if W == 1
pex sec2_1_war
regress C X if W == 0
pex sec2_1_peace

* 2.2 earnings and education (Mroz)
grload F5.1
keep if LFP == 1
generate double lnearn = ln(WHRS*WW)
generate double WA2 = WA^2
regress lnearn WE
pex sec2_2_one
regress lnearn WE WA
pex sec2_2_two
regress lnearn WE WA WA2
pex sec2_2_three

* 2.3 gasoline market
grload F2.2
generate double lnG = ln(GASEXP/(POP*GASP))
generate double lninc = ln(INCOME)
generate double lnpg = ln(GASP)
generate double lnpnc = ln(PNC)
generate double lnpuc = ln(PUC)
regress lnG lninc lnpg lnpnc lnpuc
pex sec2_3

parity_close
