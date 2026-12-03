* Facure, Causal Inference in Python, Chapter 3 -- Graphical Causal Models
* (ch03.do). Reads the draws written by ch03_graphical_models.py.
clear all
do cip_setup.do
parity_open ch03

clear
input profits_prev_6m consultancy profits_next_6m
1 0 1
1 0 1.1
1 1 1.2
5 0 5.5
5 1 5.7
5 1 5.7
end
regress profits_next_6m consultancy
pex ex3_1
regress profits_next_6m i.profits_prev_6m##i.consultancy
pnum ex3_2 effect_prev1 _b[1.consultancy] effect_prev5 _b[1.consultancy]+_b[5.profits_prev_6m#1.consultancy]

cipcsv ch03_nps.csv sim
regress nps new_feature
pex ex3_3
regress nps new_feature if responded == 1
pex ex3_4
local out
forvalues r = 0/1 {
    forvalues t = 0/1 {
        foreach c in nps_0 nps_1 {
            quietly summarize `c' if responded == `r' & new_feature == `t'
            local out `out' `c'_r`r'_t`t' `r(mean)'
        }
    }
}
forvalues t = 0/1 {
    quietly summarize responded if new_feature == `t'
    local out `out' responded_t`t' `r(mean)'
}
pnum ex3_5 `out'

parity_close
