* ---- Blocking
* Simple Directed Acyclic Graph (DAG) of college education on earnings
clear

set seed 1000
set obs 10000

gen background = rnormal()
gen pe = 1 + (1)*background + rnormal()
gen income = 1 + (5)*pe + rnormal()
gen college = 1 + (1)*background + (1)*pe + (1)*income + rnormal()
gen earnings = 1 + (2)*college + (1)*income + rnormal()

* Treatment effect of college on earnings is 2

* Naive model is biased
reg earnings college, robust // 2.76

* Only thing needed to satisfy the backdoor criterion is to control for family income, bc family income is a noncollider on all three backdoor paths from college to earnings
reg earnings college income, robust // 1.995

* ---- Movie Stars and Controlling for Colliders
clear all 
set seed 3444 

* 2500 independent draws from standard normal distribution 
set obs 2500 
generate beauty=rnormal() 
generate talent=rnormal() 

* Creating the collider variable (star) 
gen score=(beauty+talent) 
egen c85=pctile(score), p(85)   
gen star=(score>=c85) 
label variable star "Movie star" 

* Conditioning on the top 15\% 
twoway (scatter beauty talent, mcolor(black) msize(small) msymbol(smx)), ytitle(Beauty) xtitle(Talent) subtitle(Aspiring actors and actresses) by(star, total)

* Regressions
reg beauty talent
reg beauty talent star

* ---- Discrimination and Collider Bias
clear all 
set obs 10000 

* Half of the population is female. 
generate female = runiform()>=0.5 

* Innate ability is independent of gender. 
generate ability = rnormal() 

* All women experience discrimination. 
generate discrimination = female 

* Data generating processes.
generate occupation = (1) + (2)*ability + (0)*female + (-2)*discrimination + rnormal() 
generate wage = (1) + (-1)*discrimination + (1)*occupation + 2*ability + rnormal() 

* Regressions

regress wage discrimination 
regress wage discrimination occupation 
regress wage discrimination occupation ability
