* Facure, Chapter 13 -- Difference-in-Differences (ch13.do).
clear all
do fb_setup.do
parity_open ch13

fbcsv billboard_impact.csv
foreach p in 0 1 {
    foreach j in 0 1 {
        quietly summarize deposits if poa == `p' & jul == `j'
        local m`p'`j' = r(mean)
    }
}
pnum ex13_1 poa_before `m10' poa_after `m11' fl_before `m00' fl_after `m01' ///
    diff_in_diff (`m11'-`m10')-(`m01'-`m00')
regress deposits c.poa##c.jul
pex ex13_2
regress deposits c.poa##c.jul, vce(robust)
lincom c.poa#c.jul
plc ex13_3

parity_close
