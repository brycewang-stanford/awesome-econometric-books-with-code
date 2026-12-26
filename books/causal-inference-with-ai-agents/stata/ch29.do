* Chapter 29. From the Trial to the Target Population
* https://brycewang-stanford.github.io/statspai-book/chapters/29-transport.html
* Run from the book's folder.
cd data/ch29

* --- Transport by weighting ---
use transport_stack, clear
logit s longterm age
predict p, pr
generate w = (1 - p) / p if s == 1
regress y a [pweight = w] if s == 1

* --- Meta-analysis and meta-regression ---
use site_trials, clear
meta set est se, studylabel(site) random(dlaird)
meta summarize, fixed
meta summarize, predinterval
meta forestplot
meta regress share_long
