* Chapter 17. Double/Debiased Machine Learning
* https://brycewang-stanford.github.io/statspai-book/chapters/17-double-ml.html
* Run from the book's folder.
cd data/ch17

* --- Lasso, with and without cross-fitting ---
use sim17, clear
dsregress y train, controls(earn-z18_3)
xporegress y train, controls(earn-z18_3) xfolds(5) rseed(17)

ddml init partial, foldvar(fold)
ddml E[Y|X]: rlasso y earn-z18_3, robust ols
ddml E[D|X]: rlasso train earn-z18_3, robust ols
ddml crossfit
ddml estimate, robust
