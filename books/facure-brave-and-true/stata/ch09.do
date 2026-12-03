* Facure, Chapter 9 -- Non Compliance and LATE (ch09.do).
* linearmodels' IV2SLS default is HC0: vce(robust) for ivregress, and
* regress, vce(robust) without its n/(n-k) factor (hc0.ado).
clear all
do fb_setup.do
parity_open ch09

fbcsv app_engagement_push.csv
regress in_app_purchase push_assigned push_delivered, vce(robust)
hc0
pex ex9_1
regress push_delivered push_assigned, vce(robust)
hc0
* the constant is zero by construction: compare the slope
lincom push_assigned
plc ex9_2
regress in_app_purchase push_assigned, vce(robust)
hc0
pex ex9_3
ivregress 2sls in_app_purchase (push_delivered = push_assigned), vce(robust)
endoglast
pex ex9_4

parity_close
