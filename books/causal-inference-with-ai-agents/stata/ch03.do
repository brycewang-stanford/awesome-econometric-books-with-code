* Chapter 3. A First Analysis, Three Ways
* https://brycewang-stanford.github.io/statspai-book/chapters/03-first-analysis.html
* Run from the book's folder.
cd data/ch03

* --- In Stata and in R: regress and feols ---
use card_1995, clear
regress lwage educ exper expersq black south smsa, vce(robust)

* --- Reading the two outputs side by side ---
foreach v in educ exper expersq black south smsa _cons {
    display "`v'" _col(12) %15.12f _b[`v'] "  " %15.12f _se[`v']
}
