*! 1.0.0, John Thompson,1 Jan 2014
program wbsrun , rclass
   version 8.2
   syntax using/ , [ Executable(string) Openbugs Background Headless Time ]
   
   
   if "`c(os)'" == "Unix" {
      local openbugs "openbugs"
      local script = subinstr(`"`using'"',"/","\",.)
      if strpos("`script'","\") == 0 local script "`c(pwd)'\`script'"
   }
   else {
      local script = subinstr(`"`using'"',"\","/",.)
      if strpos("`script'","/") == 0 local script "`c(pwd)'/`script'"
   }
   
   if "`openbugs'" != "" & "`headless'" != "" local headless "/HEADLESS"
   else local headless ""
   
   if "`openbugs'" != "" local version "OPENBUGS"
   else local version "WINBUGS"
   
   if "`executable'" == "" {
      
      local file : sysdir PERSONAL
      tempname fh
      confirm file `file'executables.txt
      
      file open `fh' using `file'executables.txt ,read
      file read `fh' inLine
      local found = 0
      while !r(eof) & `found' == 0 {
         tokenize `"`inLine'"', parse(", ")
         if upper("`1'") == "`version'" {
            local executable "`3'"
            local found = 1
         }
         file read `fh' inLine
      }
      file close `fh'
   }
   else confirm file `"`executable'"'
   
   if "`time'" != "" {
      timer clear 1
      timer on 1
   }
   if "`c(os)'" == "Unix" {
      if c(console) == "console" | "`background'" == "" {
         shell "`executable'" `par' "`script'" `headless'
      }
      else {
         winexec "`executable'" `par' "`script'" `headless'
      }
   }
   else {
      if "`background'" == "" {
         shell "`executable'" /PAR "`script'" `headless'
      }
      else {
         winexec "`executable'" /PAR "`script'" `headless'
      }
   }
   if "`time'" != "" {
      timer off 1
      qui timer list 1
      di "Run time: " r(t1) "s"
      return local time = r(t1)
   }
   
   
end
