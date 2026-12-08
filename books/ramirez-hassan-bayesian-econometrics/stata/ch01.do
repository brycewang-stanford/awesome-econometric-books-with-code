* Ramirez-Hassan, Introduction to Bayesian Econometrics, Chapter 1 (ch01.do).
clear all
do bh_setup.do
parity_open ch01

* 1.1 Bayes' rule
local pr = 2/(117e9)
pnum ex1_1 disease (.002*.98)/(.002*.98+.998*.02) resurrection (`pr'*.9999999)/(`pr'*.9999999+(1-`pr')*.5)

* 1.2 Poisson-gamma, vague prior: y = (0,3,2,1,0)
local a0 = 0.001
local b0 = 1/0.001
local an = `a0' + 6
local bn = `b0'/(`b0'*5+1)
local p = `bn'/(`bn'+1)
pnum ex1_2 prior_mean `a0'*`b0' prior_var `a0'*`b0'^2 post_shape `an' post_scale `bn' post_mean `an'*`bn' pred_pos 1-(1-`p')^`an'

* 1.3 decision theory with the book's empirical-Bayes prior (R's optim stopping point)
local aeb = 53.334826982121399
local beb = 0.022523911542884
local sh = 6 + `aeb'
local sc = `beb'/(5*`beb'+1)
local nbp = `sc'/(`sc'+1)
pnum ex1_3 mean `sh'*`sc' median invgammap(`sh',.5)*`sc' q667 invgammap(`sh',2/3)*`sc' p_h0 gammap(`sh',1/`sc') ci_lo invgammap(`sh',.025)*`sc' ci_hi invgammap(`sh',.975)*`sc' pred `nbp'/(1-`nbp')*`sh'

parity_close
