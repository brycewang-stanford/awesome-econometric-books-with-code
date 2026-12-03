* Baum, IMEUS 2e, Appendix A -- getting data into Stata (author's
* appendixa.do). Numbered ex11_1, ex11_2, ... (the parity tool needs a
* number: 11 stands for Appendix A).
clear all
do bm_setup.do
parity_open ch11
local here "`c(pwd)'"
cd "$im"

clear
infile str2 state members prop potential using appa_1.txt
psumm ex11_1 members prop potential

clear
infile str2 state members prop potential str20 state_name key using appa_2.txt
psumm ex11_2 members prop potential key

clear
infile str2 state members prop potential str20 state_name key using appa_3.txt
psumm ex11_3 members prop potential key
pnum ex11_3_nh len strlen(state_name[4])

clear
import delimited using appa_4.txt
psumm ex11_4 members prop potential key
pnum ex11_4_nh len strlen(state_name[4])

clear
infix using 09289-infix.dct
psumm ex11_5 v1 v4 v5 v6 v7 v8 v9 v10 v13 v14 v15 v17 v19 v20 v21

clear
infile using 09289-0001-data.dct
psumm ex11_6 V1 V4 V5 V6 V7 V8 V9 V10 V13 V14 V15 V17 V19 V20 V21

cd "`here'"
parity_close
