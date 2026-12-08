* Greene, Econometric Analysis (8th ed.), Chapter 5 (ch05.do).
clear all
do gr_setup.do
parity_open ch05

* 5.1 Monet, robust standard errors
grload F4.1
generate double lnP = ln(PRICE)
generate double lnArea = ln(HEIGHT*WIDTH)
generate double Aratio = WIDTH/HEIGHT
regress lnP lnArea Aratio, vce(robust)
pex sec5_1

* 5.2 earnings with children at home
grload F5.1
generate KIDS = (KL6 + K618) > 0
keep if LFP == 1
generate double lnearn = ln(WHRS*WW)
generate double WA2 = WA^2
regress lnearn WA WA2 WE KIDS
pex sec5_2
psc sec5_2_F e(F)

* 5.3 investment and the real interest rate
grload F5.2
generate trend = _n
generate double lninv = ln(REALINVS)
generate double lngdp = ln(REALGDP)
generate double realr = TBILRATE - INFL
regress lninv TBILRATE INFL lngdp trend if trend > 1
pex sec5_3
local rss_u = e(rss)
test TBILRATE + INFL = 0
psc sec5_3_test r(F)
regress lninv realr lngdp trend if trend > 1
pex sec5_3_r
pnum sec5_3_rss unrestricted `rss_u' restricted e(rss)

* 5.5 J test
generate double lnC = ln(REALCONS)
generate double lnY = ln(REALDPI)
tsset trend
generate double lagC = L.lnC
generate double lagY = L.lnY
regress lnC lnY lagC
pex sec5_5_a
predict double fitA
regress lnC lnY lagY
pex sec5_5_b
predict double fitB
regress lnC lnY lagY fitA
pex sec5_5_jb
regress lnC lnY lagC fitB
pex sec5_5_ja

* 5.4 translog production function
grload F5.3
generate double lnY = ln(VALUEADD)
generate double lnL = ln(LABOR)
generate double lnK = ln(CAPITAL)
generate double lnL2 = 0.5*lnL^2
generate double lnK2 = 0.5*lnK^2
generate double lnLK = lnL*lnK
regress lnY lnL lnK lnL2 lnK2 lnLK
pex sec5_4
test lnL2 lnK2 lnLK
psc sec5_4_cd_test r(F)
regress lnY lnL lnK
pex sec5_4_cd
test lnL + lnK = 1
psc sec5_4_crs r(F)

parity_close
