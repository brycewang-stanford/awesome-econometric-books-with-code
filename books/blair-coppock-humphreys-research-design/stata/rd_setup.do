* Common setup for the Blair, Coppock and Humphreys do-files: paths to the
* simulated data written by the chapter scripts (rdss_sim.simulate) and to
* the CSV copies of the real data (written by ch09_answer_strategy.py and ch21_preanalysis.py).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
local c : env RDSS_CACHE
if "`c'" == "" local c "`: env HOME'/.cache/rdss-data"
global sim "`c'/sim"
global csv "`c'/csv"
