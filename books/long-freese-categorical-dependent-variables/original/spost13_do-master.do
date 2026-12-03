capture log close X
log using spost13_do-master, name(X) replace text

//  program: spost13_do.do
//  task:    master do-file for spost13_do.pkg
//  author:  jsl 2014-08-05

spost13which

do tutorial.do
do rm3ch2-stata.do
do rm3ch3-esttestfit.do
do rm3ch4-interp.do
do rm3ch5-binary-esttestfit.do
do rm3ch6-binary-interp.do
do rm3ch7-ordinal.do
do rm3ch8-nominal.do
do rm3ch9-count.do

log close X
exit
