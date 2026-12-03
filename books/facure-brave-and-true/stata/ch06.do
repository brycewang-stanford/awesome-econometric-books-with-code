* Facure, Chapter 6 -- Grouped and Dummy Regression (ch06.do).
clear all
do fb_setup.do
parity_open ch06

fbcsv wage.csv
keep wage lhwage educ IQ
regress lhwage educ
pex ex6_1
preserve
collapse (mean) lhwage (count) count=lhwage, by(educ)
regress lhwage educ [aweight=count]
pex ex6_2
regress lhwage educ
pex ex6_3
restore
collapse (mean) lhwage IQ (count) count=lhwage, by(educ)
regress lhwage educ IQ [aweight=count]
pex ex6_4

fbcsv wage.csv
gen hwage = wage/hours
gen T = educ > 12
regress hwage T
pex ex6_5
regress hwage T IQ
pex ex6_6
regress hwage T IQ c.T#c.IQ
pex ex6_7
regress hwage i.educ
pex ex6_8
summarize hwage if educ == 9
local m9 = r(mean)
summarize hwage if educ == 17
pnum ex6_9 mean_9 `m9' diff_17_9 r(mean)-`m9'

* pd.qcut(IQ, 4): quartiles by linear interpolation, (n-1)p, bins closed on the right
sort IQ
local n = _N
local cuts
foreach p in 0.25 0.5 0.75 {
    local h = (`n' - 1)*`p'
    local lo = floor(`h')
    local q = IQ[`lo'+1] + (`h' - `lo')*(IQ[`lo'+2] - IQ[`lo'+1])
    local cuts `cuts' `q'
}
tokenize `cuts'
gen IQ_bins = cond(IQ <= `1', 0, cond(IQ <= `2', 1, cond(IQ <= `3', 2, 3)))
regress hwage i.educ i.IQ_bins
pex ex6_10

parity_close
