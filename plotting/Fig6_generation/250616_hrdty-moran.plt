set terminal postscript enhanced color eps "Helvetica" 24
set tics scale 2

a = 100
b = 200

c = 400

set object 1 rect from a, -1 to b, 1 back lw 0 lc rgb "white"  fillcolor rgb "red" fill solid 0.1 noborder
set object 2 rect from b, -1 to c, 1 back lw 0 fillcolor rgb "cyan" fill solid 0.1 noborder
set object 3 rect from 0, -1 to a, 1 back lw 0 fillcolor rgb "grey" fill solid 0.1 noborder



set arrow 1 from a, -1 to a, 1 lc rgb 'white' lw 6 dt (4,4) nohead 
set arrow 2 from b, -1 to b, 1 lc rgb 'white' lw 6 dt (4,4) nohead 


binwidth = 0.5
bin(x,width)=width*floor(x/width)

set xlabel "Time"
#set ylabel "Freq. diff. b.w. X_1- and X_2-dominants"
set ylabel "Fraction of compartments"

set xr [0:400]
set ytics 1
set xtics 100



N = 100


set yr [0:1]
set key center right


set output '250616_hrdty_moran_gd.eps'
p  '250616_hrdty_moran_gd_0' u 1:(($2)/N) w l lc "red" lw 4 ti "X_1-dmnt", '250616_hrdty_moran_gd_0' u 1:(($3)/N) w l lc "blue" lw 4 ti "X_2-dmnt", '250616_hrdty_moran_gd_0' u 1:(($4)/N) w l lc "grey" lw 4 ti "neither"

set output '250616_hrdty_moran_gd_too-var.eps'
p  '250616_hrdty_moran_gd_1' u 1:(($2)/N) w l lc "red" lw 4 ti "X_1-dmnt", '250616_hrdty_moran_gd_1' u 1:(($3)/N) w l lc "blue" lw 4 ti "X_2-dmnt", '250616_hrdty_moran_gd_1' u 1:(($4)/N) w l lc "grey" lw 4 ti "neither"

set output '250616_hrdty_moran_gd_too-dif.eps'
p  '250616_hrdty_moran_gd_2' u 1:(($2)/N) w l lc "red" lw 4 ti "X_1-dmnt", '250616_hrdty_moran_gd_2' u 1:(($3)/N) w l lc "blue" lw 4 ti "X_2-dmnt", '250616_hrdty_moran_gd_2' u 1:(($4)/N) w l lc "grey" lw 4 ti "neither"