* Chapter 19. Sensitivity to Unmeasured Confounding
* https://brycewang-stanford.github.io/statspai-book/chapters/19-sensitivity.html
* Run from the book's folder.
cd data/ch19

* --- In StatsPAI, Stata and R ---
use nhefs19, clear
local x sex race age age_sq wt71 wt71_sq smokeintensity smokeintensity_sq ///
    smokeyrs smokeyrs_sq education_* exercise_* active_*
sensemakr wt82_71 qsmk `x', treat(qsmk) gbenchmark(age age_sq) gname(age) kd(1 2 3) suppress
evalue rr 1.595, lcl(1.392) ucl(1.827)
quietly regress wt82_71 qsmk `x'
psacalc delta qsmk, rmax(`=1.3*e(r2)')
psacalc beta qsmk, rmax(`=1.3*e(r2)')

use pairs19, clear
rbounds diff, gamma(1 (0.1) 2)
