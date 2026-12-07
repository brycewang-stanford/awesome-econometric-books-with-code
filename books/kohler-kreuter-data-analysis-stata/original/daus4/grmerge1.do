// Schematic representation of non-rectangular merge
// kkstata@web.de

version 19.5
preserve
clear

input x key str4 id
1 90 1
6 90 1
1 85 2
6 85 4
1 80 4
6 80 5
1 75 5
6 75 6
1 70 6
6 70 8
1 65 7
6 65 9
1 60 8
6 60 10
1 55 11
6 55 11
1 50 12
6 50 13
1 45 etc.
6 45 etc.
end

generate keybig = key if x == 1
generate keysmall = key if x == 6
separate key if id ~= "etc." , by(id)

foreach var of varlist key1-key12 {
   local linepart `"`linepart' || line `var' x, c(l) clstyle(p1)"'
}
        
local opt "connect(l) ms(i) clstyle(p1) legend(off)"

twoway  ///
   || sc keybig keysmall x, ms(i..) mlabel(id id) mlabpos(9 3) mlabsize(*1.5..) /// The keys
   || scatteri   40 2 97 2, `opt' clstyle(p2) /// The dashed lines 
   || scatteri   40 7 97 7, `opt' clstyle(p2) /// 
   || scatteri   40 0 97 0, `opt'  /// The boxes
   || scatteri 97 0 97 4, `opt'  ///
   || scatteri 97 4   40 4, `opt'  ///
   || scatteri   40 4   40 0, `opt'  ///
   || scatteri   40 5 97 5, `opt'  ///
   || scatteri 97 5 97 9, `opt'  ///
   || scatteri 97 9   40 9, `opt'  ///
   || scatteri   40 9   40 5, `opt'  ///
   `linepart'                      /// The key-connections 
  text(95 1 "{it:Key}", size(*1.5) ) /// The Chart-Junk
  text(95 3 "{it:Var 1}", size(*1.5) ) ///  
  text(95 6 "{it:Key}", size(*1.5) ) ///
  text(95 8 "{it:Var 2}", size(*1.5) ) ///
  text(97 2 "{bf:File 1}", placement(n) size(*1.5) ) ///
  text(97 7 "{bf:File 2}", placement(n) size(*1.5) ) ///
  plotregion(style(none))  /// 
  xscale(off) yscale(off range(40 100)) ylabel(, nogrid) scheme(s1mono) ///
  ysize(3)

exit
