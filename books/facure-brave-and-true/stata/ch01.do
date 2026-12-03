* Facure, Chapter 1 -- Introduction to Causality (ch01.do).
* Reads the simulated schools written by ch01_introduction_to_causality.py.
clear all
do fb_setup.do
parity_open ch01

fbcsv ch01_tablets.csv sim
regress enem_score Tablet
pex ex1_1

clear
input i Y0 Y1 T Y TE
1 500 450 0 500 -50
2 600 600 0 600 0
3 800 600 1 600 -200
4 700 750 1 750 50
end
summarize TE
local ate = r(mean)
summarize TE if T == 1
local att = r(mean)
regress Y T
pnum ex1_2 ate `ate' att `att' naive_difference _b[T]

parity_close
