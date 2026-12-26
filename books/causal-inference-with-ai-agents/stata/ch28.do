* Chapter 28. Mediation and Mechanisms
* https://brycewang-stanford.github.io/statspai-book/chapters/28-mediation.html
* Run from the book's folder.
cd data/ch28

* --- sp.mediate, and three Stata commands ---
use med28, clear
mediate (gain age) (appetite age) (quit), nointeraction

paramed gain, avar(quit) mvar(appetite) cvars(age) a0(0) a1(1) m(0) ///
    yreg(linear) mreg(linear) nointeraction
medeff (regress appetite quit age) (regress gain quit appetite age), ///
    mediate(appetite) treat(quit) sims(1000) seed(28)

* --- How wrong would the assumption have to be? sp.mediate_sensitivity ---
use med28u, clear
medsens (regress appetite quit age) (regress gain quit appetite age), ///
    mediate(appetite) treat(quit) sims(200)
