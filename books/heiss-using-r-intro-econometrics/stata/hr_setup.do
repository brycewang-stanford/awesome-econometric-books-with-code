* Common set-up of the reference runs: the parity helpers, the data cache
* (python hr_data.py writes every data set there as .dta) and hp_draws(),
* which reads the random draws a chapter script saved with save_draws().
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env HEISSR_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/heiss-r-data"
global hd "`cache'"
mata:
// r x c doubles, row-major, after skipping `skip' doubles of the file
real matrix hp_draws(string scalar name, real scalar r, real scalar c, | real scalar skip)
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
