* Common set-up of the Imbens-Rubin reference runs: parity helpers, the data
* cache of ir_data.py ($ird), and the programs that build the samples the
* chapter scripts use (earnings in $1,000, zero-earnings indicators).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env IR_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/ir-data"
global ird "`cache'"

capture program drop ir_prep
program define ir_prep
    foreach v in re74 re75 re78 {
        quietly generate double k`v' = `v' / 1000
        drop `v'
        rename k`v' `v'
    }
    quietly generate double u74 = re74 == 0
    quietly generate double u75 = re75 == 0
    foreach v in treat age education black hispanic married nodegree {
        quietly recast double `v'
    }
end

capture program drop ir_nsw
program define ir_nsw
    use "$ird/dehejia_nsw_dw.dta", clear
    drop data_id
    ir_prep
end

capture program drop ir_lalonde
program define ir_lalonde
    * ir_lalonde cps|psid : NSW treated + comparison group
    args comp
    use "$ird/dehejia_nsw_dw.dta", clear
    keep if treat == 1
    append using "$ird/dehejia_`comp'_controls.dta"
    drop data_id
    ir_prep
end
