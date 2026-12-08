* Cameron, Analysis of Economics Data (2022)
* Chapter 8 -- case studies for bivariate regression (aed_ch08.do).
clear all
do aed_setup.do
parity_open ch08

* --- 8.1 health outcomes
use "$dd/AED_HEALTH2009.DTA", clear
psumm sec8_1_summ gdppc hlthpc hlthgdp lifeexp infmort
regress lifeexp hlthpc
pex sec8_1_life
regress lifeexp hlthpc, vce(robust)
pex sec8_1_life_rob
regress lifeexp hlthpc if code!="USA"
pex sec8_1_life_nous
regress lifeexp hlthpc if code!="USA", vce(robust)
pex sec8_1_life_nous_rob
regress infmort hlthpc
pex sec8_1_inf
regress infmort hlthpc, vce(robust)
pex sec8_1_inf_rob

* --- 8.2 health expenditures
regress hlthpc gdppc
pex sec8_2_spend
regress hlthpc gdppc, vce(robust)
pex sec8_2_spend_rob
regress hlthpc gdppc if (code!="USA" & code!="LUX")
pex sec8_2_spend_sub
regress hlthpc gdppc if (code!="USA" & code!="LUX"), vce(robust)
pex sec8_2_spend_sub_rob
regress lnhlthpc lngdppc
pex sec8_2_loglog
test lngdppc = 1
ptest sec8_2_test F
regress lnhlthpc lngdppc, vce(robust)
pex sec8_2_loglog_rob

* --- 8.3 CAPM (data are tsset by date)
use "$dd/AED_CAPM.DTA", clear
psumm sec8_3_summ rm rf rko rtgt rwmt rm_rf rko_rf rtgt_rf rwmt_rf
regress rko_rf rm_rf
pex sec8_3_ko
test rm_rf = 1
ptest sec8_3_test F
regress rko_rf rm_rf, vce(robust)
pex sec8_3_ko_rob
predict double rko_res, res
correlate rko_res l.rko_res
pnum sec8_3_rescorr corr r(rho)
newey rko_rf rm_rf, lag(13)
pex sec8_3_ko_newey

* --- 8.4 Okun's law (data are tsset by year)
use "$dd/AED_GDPUNEMPLOY.DTA", clear
psumm sec8_4_summ rgdpgrowth uratechange
regress rgdpgrowth uratechange
pex sec8_4_okun
test uratechange = -2
ptest sec8_4_test F
correlate rgdp l.rgdp
pnum sec8_4_corr_level corr r(rho)
pcorrgram sec8_4_corrgram_level rgdp 10
correlate rgdpgrowth l.rgdpgrowth
pnum sec8_4_corr_growth corr r(rho)
pcorrgram sec8_4_corrgram_growth rgdpgrowth 10
newey rgdpgrowth uratechange, lag(5)
pex sec8_4_okun_newey
regress rgdpgrowth uratechange, vce(robust)
pex sec8_4_okun_rob

parity_close
