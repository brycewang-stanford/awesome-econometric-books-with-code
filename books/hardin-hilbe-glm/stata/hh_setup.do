* Common set-up of the reference runs: the parity helpers and the data cache
* (python glm4_data.py downloads the book's data there and writes the
* simulated data sets, drawn in Python, to its sim/ folder).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env GLM4_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/glm4-data"
global hh "`cache'"
global sim "`cache'/sim"
* Tight convergence: glm's default Newton-Raphson and IRLS tolerances stop
* short of the maximum (by 1e-6 in the coefficients, which moves observed-
* information standard errors by up to 0.2%). StatsPAI iterates further.
global tight tolerance(1e-12) ltolerance(1e-14)
global irtight ltolerance(1e-12)
