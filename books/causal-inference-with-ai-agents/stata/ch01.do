* Chapter 1. Causal Questions in Three Languages
* https://brycewang-stanford.github.io/statspai-book/chapters/01-causal-questions.html
* Run from the book's folder.
cd data/ch01

* --- Association is not causation: one dataset, two answers ---
* the same two regressions, with obs and rct saved as .dta files
use obs, clear
regress earnings training, vce(hc2)

use rct, clear
regress earnings training, vce(hc2)
