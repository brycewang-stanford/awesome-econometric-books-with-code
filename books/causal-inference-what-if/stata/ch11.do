* What If, Chapter 11 (programs 11.1-11.3): why model? -- Stata reference run
* of chapter11.do (Eleanor Murray). Graphs are left out.
clear all
do wif_setup.do
parity_open ch11

* Program 11.1  Sample means by treatment level
input A Y
1 200
1 150
1 220
1 110
1 50
1 180
1 90
1 170
0 170
0 30
0 70
0 110
0 80
0 50
0 10
0 20
end
foreach a in 0 1 {
    qui summarize Y if A == `a'
    psc ex11_1_a`a' r(mean)
}
clear
input A Y
1 110
1 80
1 50
1 40
2 170
2 30
2 70
2 50
3 110
3 50
3 180
3 130
4 200
4 150
4 220
4 210
end
forvalues a = 1/4 {
    qui summarize Y if A == `a'
    psc ex11_1_fig2_a`a' r(mean)
}

* Program 11.2  Two-parameter linear model
clear
input A Y
3 21
11 54
17 33
23 101
29 85
37 65
41 157
53 120
67 111
79 200
83 140
97 220
60 230
71 217
15 11
45 190
end
regress Y A
pex ex11_2_fig3
lincom _b[_cons] + 90*_b[A]
plc ex11_2_at90
clear
input A Y
1 200
1 150
1 220
1 110
1 50
1 180
1 90
1 170
0 170
0 30
0 70
0 110
0 80
0 50
0 10
0 20
end
regress Y A
pex ex11_2_fig1

* Program 11.3  Three-parameter model
clear
input A Y
3 21
11 54
17 33
23 101
29 85
37 65
41 157
53 120
67 111
79 200
83 140
97 220
60 230
71 217
15 11
45 190
end
gen Asq = A*A
regress Y A Asq
pex ex11_3
lincom _b[_cons] + 90*_b[A] + 90*90*_b[Asq]
plc ex11_3_at90

parity_close
