* Facure, Chapter 2 -- Randomised Experiments (ch02.do).
clear all
do fb_setup.do
parity_open ch02

fbcsv online_classroom.csv
gen class_format = cond(format_ol == 1, "online", cond(format_blended == 1, "blended", "face_to_face"))
* pandas' groupby().mean() skips missing values variable by variable
local out
foreach g in blended face_to_face online {
    foreach c in gender asian black hawaiian hispanic unknown white falsexam {
        quietly summarize `c' if class_format == "`g'"
        local out `out' `c'_`g' `r(mean)'
    }
}
pnum ex2_1 `out'

regress falsexam format_ol format_blended
pex ex2_2

parity_close
