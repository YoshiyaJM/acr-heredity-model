set terminal postscript enhanced color eps "Helvetica" 24
set tics scale 2

set object 1 rect from 50, -1 to 100, 1 back lw 0 lc rgb "white"  fillcolor rgb "red" fill solid 0.1 noborder
set object 2 rect from 100, -1 to 200, 1 back lw 0 fillcolor rgb "cyan" fill solid 0.1 noborder
set object 3 rect from 0, -1 to 50, 1 back lw 0 fillcolor rgb "grey" fill solid 0.1 noborder

set arrow 1 from 50, -1 to 50, 1 lc rgb 'white' lw 6 dt (4,4) nohead 
set arrow 2 from 100, -1 to 100, 1 lc rgb 'white' lw 6 dt (4,4) nohead 


binwidth = 0.5
bin(x,width)=width*floor(x/width)

set xlabel "Generations"
#set ylabel "Ratio of X_1-dominant"
set ylabel "Freq. diff. b.w. X_1- and X_2-dominants"

set xr [0:200]
#set yr [0:1]
#set ytics 0.5
set yr [-1:1]
set ytics 1
set xtics 50

set key right top

#set output 'hrdty-moran_e_0.45_k_8_V10000_N1000.eps'
#p 'hrdty-moran_e_0.45_k_8_V10000_N1000' u 1:($2/1000.) w l lc black lw 4 ti "V = 10^4",   'hrdty-moran_e_0.45_k_8_V100_N1000' u 1:($2/1000.) w l lc black lw 4 dt(2,2) ti "&{V = }10^2"

N = 1000

set output '231018_hrdty-moran_N1000.eps'
p  '231018_hrdty-moran_V1000_N1000_m3-3-2_num-profile' u 1:(($2-$3)/N) w l lc black lw 4 noti, '231018_hrdty-moran_V50_N1000_m3-3-2_num-profile' u 1:(($2-$3)/N) w l lc black lw 4 dt(2,2) ti 'too var.', '231018_hrdty-moran_V1000_N1000_m3-4-2_num-profile' u 1:(($2-$3)/N) w l lc black lw 4 dt(8,4) ti 'too diff. rep.'

set yr [0:1]
set key center right

#set output '231018_hrdty-moran_N1000-2.eps'
#p  '231018_hrdty-moran_V1000_N1000_m3-3-2_num-profile' u 1:(($2)/N) w l lc "red" lw 4 ti "X_1-dmnt", '231018_hrdty-moran_V1000_N1000_m3-3-2_num-profile' u 1:(($3)/N) w l lc "blue" lw 4 ti "X_2-dmnt", '231018_hrdty-moran_V1000_N1000_m3-3-2_num-profile' u 1:(($4)/N) w l lc "grey" lw 4 ti "neither"

set output '240607_hrdty-moran.eps'
p  '240607_hrdty-moran' u 1:(($2)/N) w l lc "red" lw 4 ti "X_1-dmnt", '240607_hrdty-moran' u 1:(($3)/N) w l lc "blue" lw 4 ti "X_2-dmnt", '240607_hrdty-moran' u 1:(($4)/N) w l lc "grey" lw 4 ti "neither"

set output '240607_hrdty-moran_too-var.eps'
p  '240607_hrdty-moran_too-var' u 1:(($2)/N) w l lc "red" lw 4 ti "X_1-dmnt", '240607_hrdty-moran_too-var' u 1:(($3)/N) w l lc "blue" lw 4 ti "X_2-dmnt", '240607_hrdty-moran_too-var' u 1:(($4)/N) w l lc "grey" lw 4 ti "neither"

set output '240607_hrdty-moran_too-dif.eps'
p  '240607_hrdty-moran_too-dif' u 1:(($2)/N) w l lc "red" lw 4 ti "X_1-dmnt", '240607_hrdty-moran_too-dif' u 1:(($3)/N) w l lc "blue" lw 4 ti "X_2-dmnt", '240607_hrdty-moran_too-dif' u 1:(($4)/N) w l lc "grey" lw 4 ti "neither"

#set output '231018_hrdty-moran_N1000-3.eps'
#p  '231018_hrdty-moran_V1000_N1000_m3-3-2_num-profile' u 1:(($2)/N) w l lc "red" lw 4 ti "X_1-dmnt", '231018_hrdty-moran_V1000_N1000_m3-3-2_num-profile' u 1:(($3)/N) w l lc "blue" lw 4 ti "X_2-dmnt", '231018_hrdty-moran_V1000_N1000_m3-3-2_num-profile' u 1:(($4)/N) w l lc "grey" lw 4 ti "neither",\
#'231018_hrdty-moran_V50_N1000_m3-3-2_num-profile' u 1:(($2)/N) w l lc "red" lw 4  dt(2,2)  noti, '231018_hrdty-moran_V50_N1000_m3-3-2_num-profile' u 1:(($3)/N) w l lc "blue" lw 4  dt(2,2)  noti, '231018_hrdty-moran_V50_N1000_m3-3-2_num-profile' u 1:(($4)/N) w l lc "grey" lw 4   dt(2,2)  noti 
#p  '231018_hrdty-moran_V50_N1000_m3-3-2_num-profile' u 1:(($2)/N) w l lc "red" lw 4 ti "X_1-dmnt", '231018_hrdty-moran_V50_N1000_m3-3-2_num-profile' u 1:(($3)/N) w l lc "blue" lw 4 ti "X_2-dmnt", '231018_hrdty-moran_V50_N1000_m3-3-2_num-profile' u 1:(($4)/N) w l lc "grey" lw 4 ti "neither"

set output '231018_hrdty-moran_N1000-4.eps'
p  '231018_hrdty-moran_V1000_N1000_m3-4-2_num-profile' u 1:(($2)/N) w l lc "red" lw 4 ti "X_1-dmnt", '231018_hrdty-moran_V1000_N1000_m3-4-2_num-profile' u 1:(($3)/N) w l lc "blue" lw 4 ti "X_2-dmnt", '231018_hrdty-moran_V1000_N1000_m3-4-2_num-profile' u 1:(($4)/N) w l lc "grey" lw 4 ti "neither"

reset

set key left top

set xr [0:400]
set xtics 100
set yr [0:1]
set ytics 0.5

set xlabel "Time"
set ylabel "Fraction of phenotypic types"

set object 1 rect from 100, 0 to 200, 1 back lw 0 lc rgb "white"  fillcolor rgb "red" fill solid 0.1 noborder
set object 2 rect from 200, 0 to 400, 1 back lw 0 fillcolor rgb "cyan" fill solid 0.1 noborder
set object 3 rect from 0, 0 to 100, 1 back lw 0 fillcolor rgb "grey" fill solid 0.1 noborder

set arrow 1 from 100, 0 to 100, 1 lc rgb 'white' lw 6 dt (4,4) nohead 
set arrow 2 from 200, 0 to 200, 1 lc rgb 'white' lw 6 dt (4,4) nohead 

#set output 'hrdty_moran_V50_e_0.5_k_8_N1000.eps'
#p 'hrdty_moran_V50_e_0.5_k_8_N1000' u 1:($2/1000.) w l lc 'red' lw 4 ti "f_1", 'hrdty_moran_V50_e_0.5_k_8_N1000' u 1:($3/1000.) w l lc 'blue' lw 4 ti "f_2", 'hrdty_moran_V50_e_0.5_k_8_N1000' u 1:($4/1000.) w l lc 'grey' lw 4 ti "f_0"

#set output 'hrdty_moran_V75_e_0.5_k_8_N1000.eps'
#p 'hrdty_moran_V75_e_0.5_k_8_N1000' u 1:($2/1000.) w l lc 'red' lw 4 ti "", 'hrdty_moran_V75_e_0.5_k_8_N1000' u 1:($3/1000.) w l lc 'blue' lw 4 ti "", 'hrdty_moran_V75_e_0.5_k_8_N1000' u 1:($4/1000.) w l lc 'grey' lw 4 ti ""

#set output 'hrdty_moran_V100_e_0.5_k_8_N1000.eps'
#p 'hrdty_moran_V100_e_0.5_k_8_N1000' u 1:($2/1000.) w l lc 'red' lw 4 ti "f_1", 'hrdty_moran_V100_e_0.5_k_8_N1000' u 1:($3/1000.) w l lc 'blue' lw 4 ti "f_2", 'hrdty_moran_V100_e_0.5_k_8_N1000' u 1:($4/1000.) w l lc 'grey' lw 4 ti "f_0"



