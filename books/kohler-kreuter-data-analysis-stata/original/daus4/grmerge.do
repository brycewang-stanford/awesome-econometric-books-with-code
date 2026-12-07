// Schematic representation of merge (rectangular data)
// kkstata@web.de

version 19.5
preserve
clear

input x key str4 id
1 90 1
6 90 1
1 85 2
6 85 2
1 80 3
6 80 3
1 75 4
6 75 4
1 70 5
6 70 5
1 65 etc.
6 65 etc.
end

generate keybig = key if x == 1
generate keysmall = key if x == 6
separate key if id ~= "etc." , by(id)
local opt "connect(l) ms(i) clstyle(p1) legend(off)"
graph twoway  ///
  || scatter keybig keysmall x, ms(i..) mlabel(id id) mlabpos(9 3) mlabsize(*1.5..) /// The keys
  || scatteri   60 2 97 2, `opt' clstyle(p2) /// The dashed lines 
  || scatteri   60 7 97 7, `opt' clstyle(p2) /// 
  || scatteri  60 0 97 0, `opt'  /// The boxes
  || scatteri 97 0 97 4, `opt'  ///
  || scatteri 97 4   60 4, `opt'  ///
  || scatteri   60 4   60 0, `opt'  ///
  || scatteri   60 5 97 5, `opt'  ///
  || scatteri 97 5 97 9, `opt'  ///
  || scatteri 97 9   60 9, `opt'  ///
  || scatteri   60 9   60 5, `opt'  ///
  || line key1-key5 x, c(L..) clstyle(p1..) /// The key-connections 
  || , ///
  text(95 1 "{it:Key}", size(*1.5) ) /// The Chart-Junk
  text(95 3 "{it:Var 1}", size(*1.5) ) ///  
  text(95 6 "{it:Key}", size(*1.5) ) ///
  text(95 8 "{it:Var 2}", size(*1.5) ) ///
  text(97 2 "{bf:File 1}", placement(n) size(*1.5) ) ///
  text(97 7 "{bf:File 2}", placement(n) size(*1.5) ) ///
  plotregion(style(none))  /// 
  xscale(off) yscale(off range(60 100)) ylabel(, nogrid) scheme(s1mono) ///
  ysize(3)

restore
exit
