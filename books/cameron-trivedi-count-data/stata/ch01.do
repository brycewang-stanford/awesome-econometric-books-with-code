* Regression Analysis of Count Data (2nd ed.), Chapter 1 -- Stata reference
* run of racd01.do: mean and variance of the four counts of Figures 1.1-1.2
* and the autocorrelations of the asthma series. The generated Poisson draw
* and the graphs are left out.
clear all
do racd_setup.do
parity_open ch01

use "$racd/racd03data", clear
pvm sec1_3_dvisits DVISITS
use "$racd/racd06data2rectrips", clear
pvm sec1_3_trips TRIPS
use "$racd/racd06data4fertilitybritish", clear
pvm sec1_3_children children
use "$racd/racd01asthmadata", clear
pvm sec1_3_asthma campbelltown
tsset time
pacf sec1_3_asthma_acf campbelltown 20
generate double sqcampbelltown = campbelltown^2
pacf sec1_3_asthma_sq_acf sqcampbelltown 20

parity_close
