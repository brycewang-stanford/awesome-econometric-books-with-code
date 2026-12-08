* Common set-up of the reference runs: the parity helpers and the data cache.
* python ros_data.py downloads the authors' data and writes CSV copies into
* <cache>/csv (full precision); the do-files import those.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env ROS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/ros-data"
global csv "`cache'/csv"
capture program drop rosuse
program define rosuse
    * rosuse <name>: import <cache>/csv/<name>.csv as doubles
    import delimited using "$csv/`1'.csv", clear asdouble case(preserve) varnames(1)
end
