* synth with the donor weights as the optimizer returns them. The installed
* command rounds them to three decimals before it forms the synthetic outcomes
* (Mata function roundmat), which moves a prediction by up to 2e-4. This file
* loads the installed program without that rounding; nothing else changes.
findfile synth.ado
local src "`r(fn)'"
tempfile exact
mata:
s = cat(st_local("src"))
hit = 0
for (i = 1; i <= rows(s); i++) {
    if (strpos(strtrim(s[i]), "mata: roundmat(") == 1) {
        s[i] = "matrix matout = " + char(96) + "wsol" + char(39)
        hit++
    }
}
if (hit != 1) _error("synth.ado has changed: check synth_exact.do")
f = fopen(st_local("exact"), "w")
for (i = 1; i <= rows(s); i++) fput(f, s[i])
fclose(f)
end
capture program drop synth
run `exact'
