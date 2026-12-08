* Common set-up of the reference runs: the parity helpers, the data cache
* (python hj_data.py writes every data set there as .dta) and hj_draws(),
* which reads the random draws a chapter script saved with save_draws().
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env HEISS_JULIA_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/heiss-julia-data"
global hd "`cache'"
mata:
// r x c doubles, row-major, after skipping `skip' doubles of the file
real matrix hj_draws(string scalar name, real scalar r, real scalar c, | real scalar skip)
{
    real scalar fh, C
    fh = fopen(st_global("hd") + "/sim/" + name + ".bin", "r")
    C = bufio()
    bufbyteorder(C, 2)
    if (args() == 4) {
        if (skip > 0) fseek(fh, 8 * skip, -1)
    }
    X = fbufget(C, fh, "%8z", r, c)
    fclose(fh)
    return(X)
}
end
