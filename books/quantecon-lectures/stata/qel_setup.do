* Common set-up of the reference runs (QuantEcon lectures): the parity
* helpers and the data cache (python qel_data.py downloads the data there
* and writes CSV copies of the text files and the simulated draws to csv/).
*   $qel   the cache folder, holding the .dta files
*   $csv   its csv/ folder
*   pse <id> <name> <b> <se> [<name> <b> <se> ...]: named numbers with
*          standard errors (expressions without spaces)
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env QEL_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/qel-data"
global qel "`cache'"
global csv "`cache'/csv"

capture program drop pse
program define pse
    gettoken id 0 : 0
    while `"`0'"' != "" {
        gettoken name 0 : 0
        gettoken b 0 : 0
        gettoken s 0 : 0
        file write pfile "`id',`name'," %21.0g (`b') "," %21.0g (`s') _n
    }
end
