* Regression and Other Stories, Chapter 22 -- Stata reference run.
do ros_setup.do
parity_open ch22
rosuse golf
glm y x, family(binomial n)
pex sec22_2_golf_grouped
generate long miss = n - y
expand 2, generate(dup)
generate byte made = dup == 0
generate long w = cond(made, y, miss)
drop if w == 0
expand w
logit made x
pex sec22_1_golf_logit
parity_close
