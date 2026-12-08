* Common set-up of the reference runs: the parity helpers, the data cache and
* the variables every do-file of the book builds. The data (hh_91.dta,
* hh_98.dta, hh_9198.dta) must be put into the cache by hand: see ../README.md.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env HIE_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/hie-data"
global dd "`cache'"
* The controls of the do-files, and iv.do's ranges `agehead-educhead lnland
* vaccess pcirr rice-oil` written out in the column order of the data files.
global X "sexhead agehead educhead lnland vaccess pcirr rice wheat milk oil egg"
global IVX "agehead sexhead educhead lnland vaccess pcirr rice wheat milk potato egg oil"

capture program drop hie_use
program define hie_use
    * use one of the data files and build lexptot, lnland and vill as the do-files do
    args name
    use "$dd/`name'.dta", clear
    gen lexptot = ln(1+exptot)
    gen lnland = ln(1+hhland/100)
    gen vill = thanaid*10+villid
end
