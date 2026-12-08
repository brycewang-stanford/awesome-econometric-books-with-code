* Sheppard, Chapter 18 (ch18.do): least squares with the Newey-West
* covariance (the notes' olsnw), applied to the Fama-French data of Chapter 31.
clear all
do pye_setup.do
parity_open ch18

pye_use famafrench
generate double ex = S1V1 - RF
generate t = _n
tsset t
local L = ceil(1.2 * _N^(1/3))
display "lags = `L'"
* olsnw: Bartlett weights 1 - j/(L+1), no small-sample factor
ivregress 2sls ex VWMe SMB HML, vce(hac nwest `L')
pex sec18_3_olsnw
regress ex VWMe SMB HML
pnum sec18_3_olsnw_r2 r2 e(r2) r2_a e(r2_a)
newey ex VWMe SMB HML, lag(`L')
pex sec18_3_newey

parity_close
