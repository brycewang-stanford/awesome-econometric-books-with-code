set more off
// make directories needed by do-files
capture mkdir data
capture mkdir eps
capture mkdir temp

// installing ado-files from the book
net from http://www.stata-press.com/data/bas
foreach pkg in wbs gbs mhs mcmc wbmod {
   net install `pkg', replace
   }

// download all the do-files
net get dofiles
// download datasets into subdirectory
cd data
net get datasets
cd ..
// download the executables.txt needed by WinBUGS
net get exec4win

// get the needed user-written packages
net sj 10-4
net install st0211, replace

quietly net sj 4-3
net install  gr0002_3, replace

ssc install rcsgen, replace
