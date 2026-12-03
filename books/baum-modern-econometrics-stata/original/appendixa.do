clear all
infile str2 state members prop potential using appa_1.txt
list

clear
infile str2 state members prop potential str20 state_name key using appa_2.txt
list

clear
type appa_3.txt
infile str2 state members prop potential str20 state_name key using appa_3.txt
list

clear
import delimited using appa_4.txt
list

clear
infix using 09289-infix.dct

clear
infile using 09289-0001-data.dct

describe

