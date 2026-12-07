program tomodel
   version 8.2
   args source model id
   
   tempname fh fhin
*--------------------------------
* Open source file   
*--------------------------------
   file open `fhin' using "`source'" , read
   file read `fhin' inLine
*--------------------------------
* find command line   
*--------------------------------
   tokenize `"`inLine'"'
   while (`"`1'"' != "tomodel" | `"`2'"' != "`source'" | ///
         `"`3'"' != "`model'" | `"`4'"' != "`id'" ) & !r(eof) {
      file read `fhin' inLine
      tokenize `"`inLine'"'
   }
   if r(eof) {
      di "Model command not found"
      file close `fhin'
	  exit(0)
   }
*--------------------------------
* Next line must be start of comment
*--------------------------------
   file read `fhin' inLine
   local start = strpos(`"`inLine'"',"/*")
   if  `start' == 0 {
      di "Model does not start with /*"
      file close `fhin'
	  exit(0)
   }
*--------------------------------
* Write contents of comment
*--------------------------------
   file open `fh' using "`model'" , write replace
   local inLine = trim(substr(`"`inLine'"',`p'+3,.))
   if strlen(`"`inLine'"') > 0 file write `fh' `"`inLine'"' _n
   file read `fhin' inLine
   while strpos(`"`inLine'"',"*/") == 0 & !r(eof) {
      file write `fh' `"`inLine'"' _n
      file read `fhin' inLine
   }
   local start = strpos(`"`inLine'"',"*/")
   if `start' > 1 {
      local inLine = trim(substr(`"`inLine'"',1,`p'-1))
      if strlen(`"`inLine'"') > 0 file write `fh' `"`inLine'"' _n
   }
   file close `fh'
   file close `fhin'
*--------------------------------
* Display what has been written
*--------------------------------
   type "`model'"
end
