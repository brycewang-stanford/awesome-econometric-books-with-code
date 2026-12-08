* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 12 (ch12.do).
clear all
do hrpa_setup.do
parity_open ch12

set obs 1000
gen double theta = (_n - 1)/999
gen double prior = betaden(8, 2, theta)
quietly summarize prior
replace prior = prior/r(sum)
gen double post = prior*binomialp(20, 12, theta)
quietly summarize post
replace post = post/r(sum)
gen double newpost = post*binomialp(30, 25, theta)
quietly summarize newpost
replace newpost = newpost/r(sum)
gen double cum = sum(newpost)
gen double tp = theta*newpost
gen double tp0 = theta*post
quietly summarize tp
local mean = r(sum)
quietly summarize tp0
local mean0 = r(sum)
quietly summarize newpost
quietly summarize theta if newpost == r(max)
local mode = r(min)
foreach q in 0.5 0.025 0.975 {
    quietly summarize theta if cum >= `q'
    local q`=subinstr("`q'", ".", "", .)' = r(min)
}
pnum ex12_1 mean `mean' median `q05' mode `mode' lower `q0025' upper `q0975' first_mean `mean0'

parity_close
