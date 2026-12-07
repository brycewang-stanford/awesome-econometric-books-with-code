/* .do file to estimate an alternative to the Hausman test of fixed versus random effects */
/* See Baltagi (2005, p67) and Davidson and MacKinnon (1993, p89) */
/* Based on program of Vince Wiggins' posting on the STATA list archive 9 Feb 2004 */


local depvar $depvar
local varlist $varlist
local id $id

tokenize `varlist'
local i 1
while "``i''" != "" {
         qui by `id': egen double M`i' = mean(``i'')
         qui by `id': gen double D`i' = ``i'' - M`i'
         local newlist `newlist' M`i' D`i'
         
         local i = `i' + 1
}

xtreg `depvar' `newlist' , re i($id) 
tempname b
matrix `b' = e(b)

qui test M1 = D1 , notest    // clear test 
local i 2
while "``i''" != "" {
          if `b'[1, colnumb(`b', "M`i'")] != 0 &   ///
             `b'[1, colnumb(`b', "D`i'")] != 0 {   
              qui test M`i' = D`i' , accum notest
          }
            
          local i = `i' + 1
          
}  
test
drop `newlist'
