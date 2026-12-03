* Facure, Causal Inference in Python, Chapter 1 -- Introduction (ch01.do).
clear all
do cip_setup.do
parity_open ch01

cipcsv xmas_sales.csv
regress weekly_amount_sold is_on_sale
pex ex1_1
regress weekly_amount_sold avg_week_sales
pex ex1_3

clear
input i y0 y1 t x
1 200 220 0 0
2 120 140 0 0
3 300 400 0 1
4 450 500 1 0
5 600 600 1 0
6 600 800 1 1
end
gen y = t*y1 + (1-t)*y0
gen te = y1 - y0
quietly summarize te
local ate = r(mean)
quietly summarize te if t == 1
local att = r(mean)
regress y t
local naive = _b[t]
quietly summarize y0 if t == 1
local b1 = r(mean)
quietly summarize y0 if t == 0
pnum ex1_2 ate `ate' att `att' naive `naive' bias `b1'-r(mean)

parity_close
