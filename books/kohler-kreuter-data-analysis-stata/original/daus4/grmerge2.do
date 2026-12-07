// Schematic representation of n:1 merges
// kkstata@web.de

version 19.5
preserve
clear

input x key str4 id
1 90 1
6 90 1
1 85 1
6 90 1
1 80 1
6 90 1
1 75 2
6 85 2
1 70 2
6 85 2
1 65 2
6 85 2
1 60 3
6 80 3
1 55 3
6 80 3
1 50 3
6 80 3
1 45 etc.
6 75 etc.
end

generate keybig = key if x == 1
generate keysmall = key if x == 6
separate key if id ~= "etc." , by(id)
local opt "connect(l) ms(i) clstyle(p1) legend(off)"
twoway  ///
   || scatter keybig keysmall x, ms(i..) mlabel(id id) mlabpos(9 3) mlabsize(*1.5..) /// The keys
   || scatteri   40 2 97 2, `opt' clstyle(p2) /// The dashed lines 
   || scatteri  66 7 97 7, `opt' clstyle(p2) /// 
   || scatteri   40 0 97 0, `opt'  /// The boxes
   || scatteri 97 0 97 4, `opt'  ///
   || scatteri 97 4   40 4, `opt'  ///
   || scatteri   40 4   40 0, `opt'  ///
   || scatteri  66 5 97 5, `opt'  ///
   || scatteri 97 5 97 9, `opt'  ///
   || scatteri 97 9  66 9, `opt'  ///
   || scatteri  66 9  66 5, `opt'  ///
   || line key1-key3 x, c(L L L) clstyle(p1 p1 p1) /// The key-connections 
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
