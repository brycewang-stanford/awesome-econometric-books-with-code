*! version 1.0.0 February 25, 2014 @ 14:07:19
*! sets up paths and does all the bayes do-files
set more off 
capture log close doall
log using doall, name(doall) replace 

clear

do mcmclibrarymata

foreach chap in 1 2 3 4 5 6 7 8 9 10 11a 11b 11c 11d 12 {
   local bname `"chapter`chap'"'
   capture noisily {
      log using `bname', name(`bname') replace // append
      do chapter`chap'
      }
   if _rc {
      display as error "`bname' failed with error code "  _rc "!"
      local badones "`badones' `chap'"
      }
   else {
      local goodones "`goodones' `chap'"
      }
   log close `bname'
   }

display as text _n "Here are the failed pseudochapters:"
display as result "  `badones'"
display as text _n "Here are the successful pseudochapters:"
display as result "  `goodones'"


log close doall
