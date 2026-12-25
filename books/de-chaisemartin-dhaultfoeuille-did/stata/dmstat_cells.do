* did_multiplegt_stat with one dummy per level of the previous treatment.
* With exact_match the command regresses on a polynomial in the previous
* treatment whose degree would fit every level exactly. For levels up to 45
* `regress` omits the nearly collinear high powers, and the fitted values are no
* longer the means of the levels. This file loads the installed program with the
* polynomial replaced by i.D1, the regression the polynomial stands for; nothing
* else changes.
findfile did_multiplegt_stat.ado
local src "`r(fn)'"
tempfile cells
mata:
s = cat(st_local("src"))
hit = 0
for (i = 1; i <= rows(s); i++) {
    if (strtrim(s[i]) == "sreturn local `" + "prefix'_pol_XX `" + "vars_pol_XX'") {
        s[i] = "sreturn local `" + "prefix'_pol_XX i.`" + "VAR'1_XX"
        hit++
    }
}
if (hit != 1) _error("did_multiplegt_stat.ado has changed: check dmstat_cells.do")
f = fopen(st_local("cells"), "w")
for (i = 1; i <= rows(s); i++) fput(f, s[i])
fclose(f)
end
run `cells'
