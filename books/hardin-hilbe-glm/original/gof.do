
* Goodness of fit Chapter
drop _all

clear
use rwm1984
glm outwork age i.kids, family(binomial) nolog
margins, dydx(*) atmeans

glm docvis i.outwork age, family(poisson) noheader nolog
margins, dydx(*) atmeans

margins, dydx(*)

glm outwork age i.kids, family(binomial) noheader nolog
margins, dydx(*)

glm docvis i.outwork i.kids, family(poisson) noheader nolog
margins, dydx(kids) atmeans

capture drop xbeta
capture drop DiscDiff
margins, dydx(kids) 

capture drop xbeta
capture drop DiscDiff
glm outwork age i.kids, family(binomial) noheader nolog
margins, dydx(kids) 

margins, dydx(kids) atmeans


