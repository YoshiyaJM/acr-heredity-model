set terminal postscript enhanced color eps "Helvetica" 28
set tics scale 2


a = 5e-4
b = 0.5

set log x

#set object 1 rect from a, 0 to b, 1  back lw 0 lc rgb "white"  fillcolor rgb "red" fill solid 0.1 noborder
#set object 2 rect from a, -1 to b, 0  back lw 0 fillcolor rgb "cyan" fill solid 0.1 noborder
#set object 3 rect from 0, -1 to 50, 1 back lw 0 fillcolor rgb "grey" fill solid 0.1 noborder

#set arrow 1 from 50, -1 to 50, 1 lc rgb 'white' lw 6 dt (4,4) nohead 
#set arrow 2 from 100, -1 to 100, 1 lc rgb 'white' lw 6 dt (4,4) nohead 

z0 = 0

set object 1 polygon from a, 1, z0 to b, 1, z0 to b, 0, z0 to a, 0, z0 lw 0 fillcolor rgb "red" fill solid 0.1 noborder behind
set object 2 polygon from a, 0, 0 to b, 0, 0 to b, -1, 0 to a, -1, 0 lw 0 fillcolor rgb "cyan" fill solid 0.1 noborder behind

set arrow 1 from a, 0,0 to b, 0,0 lc rgb 'black' lw 3 dt (4,4) nohead  back

set ticslevel 0
set tics front

set xr [a:b]
set xtics ("10^{-3}" 1e-3, "10^{-2}" 1e-2,"10^{-1}" 1e-1)
set yr [-1:1]
set zr [0:0.04]
set ztic 0.01

set tics front

#set palette defined (0 "white", 1 "dark-yellow")

set ylabel "Diff. in conc. (x_1 - x_2)" offset 1.5,0 rotate parallel
set xlabel "Degree of diff. repro. ({/Symbol g})" offset 0,-0.5 rotate parallel

set zlabel "Frequency"  rotate by 90

#set pm3d map

#set object 1 rect from a, 1 to b, 0 back lw 0  fillcolor rgb "#00FF0000" fill solid 0.1 noborder front
#set object 2 rect a, 0 to b, -1 back lw 0  fillcolor rgb "blue"  fillstyle transparent solid 0.1 noborder front



set xyplane at 0

#set palette defined (0  "#00000000", 1  "#0000FF00")

set output "hrdty_diff-repro.eps"
#p 'hrdty_m2_bif_e_0.5_k_8_dt_1' every ::::65 u ($1-1):(-($4-$6)*exp($1)) w l lc black lw 12 noti, 'hrdty_m2_bif_e_0.5_k_8_dt_1' u (1-$1):(($4-$6)*exp($1)) w l lc black lw 12 noti, 0 lw 5 lc black dt (2,2) noti

transparent_blue = '#CC000080'
transparent_grey = '#CC999999'

sp 'hrdty_diff-repro_cm-2.txt' w filledcurve lc rgb transparent_grey noti,  'hrdty_diff-repro_cm-2.txt' w l lw 4 lc black noti,  'hrdty_m2_bif_e_0.5_k_8_dt_1' every ::::65 u ($1-1):(-($4-$6)*exp($1)):(0) w l lc rgb "#00000000" lw 4 noti, 'hrdty_m2_bif_e_0.5_k_8_dt_1' u (1-$1):(($4-$6)*exp($1)):(0) w l lc rgb "#00000000" lw 4 noti
#sp 'hrdty_diff-repro_cm-2.txt' w l lw 4 noti, 'hrdty_m2_bif_e_0.5_k_8_dt_1' every ::::65 u ($1-1):(-($4-$6)*exp($1)):(0) w l lc rgb "#00000000" lw 4 noti, 'hrdty_m2_bif_e_0.5_k_8_dt_1' u (1-$1):(($4-$6)*exp($1)):(0) w l lc rgb "#00000000" lw 4 noti

set xlabel "Volume (V)" offset 0,-0.5 rotate parallel

a = 2
b = 2000
set xtics ("10" 10, "10^2" 100,"10^3" 1000)

set object 1 polygon from a, 1, z0 to b, 1, z0 to b, 0, z0 to a, 0, z0 lw 0 fillcolor rgb "red" fill solid 0.1 noborder behind
set object 2 polygon from a, 0, 0 to b, 0, 0 to b, -1, 0 to a, -1, 0 lw 0 fillcolor rgb "cyan" fill solid 0.1 noborder behind

set arrow 1 from a, 0,0 to b, 0,0 lc rgb 'black' lw 3 dt (4,4) nohead  back

set xr [a:b]
set zr [0:5.]
set ztics 1
set format z "%.1f"
set output "240710_hrdty_diff-V_g0.eps"
fname = "240710_hrdtyG_volch_g0"

x1 =  (0.284367 - 0.0808549) * exp(1)

set arrow 2 from a, x1,0 to b, x1,0 lc rgb 'black' lw 4 nohead  back
set arrow 3 from a, -x1,0 to b, -x1,0 lc rgb 'black' lw 4 nohead  back


sp for[i=0:45:8] fname i i w filledcurve lc rgb transparent_grey noti, for[i=0:45:8] fname i i w l lw 4 lc black noti,  'hrdty_m2_bif_e_0.5_k_8_dt_1' every ::::65 u ($1-1):((0.284367 - 0.0808549) * exp(1)):(0) w l lc rgb "#00000000" lw 4 noti, 'hrdty_m2_bif_e_0.5_k_8_dt_1' u (1-$1):(($4-$6)*exp($1)):(0) w l lc rgb "#00000000" lw 4 noti

x1 =  (0.327056 - 0.077695) * exp(0.9)
x2 = (0.24358 - 0.085411) * exp(1.1)

set arrow 2 from a, x1,0 to b, x1,0 lc rgb 'black' lw 4 nohead  back
set arrow 3 from a, -x1,0 to b, -x1,0 lc rgb 'black' lw 4 nohead  back

set output "240710_hrdty_diff-V_g0.1.eps"
fname = "240710_hrdtyG_volch_g0.1"
sp for[i=0:45:8] fname i i w filledcurve lc rgb transparent_grey noti, for[i=0:45:8] fname i i w l lw 4 lc black noti,  'hrdty_m2_bif_e_0.5_k_8_dt_1' every ::::65 u ($1-1):(-($4-$6)*exp($1)):(0) w l lc rgb "#00000000" lw 4 noti, 'hrdty_m2_bif_e_0.5_k_8_dt_1' u (1-$1):(($4-$6)*exp($1)):(0) w l lc rgb "#00000000" lw 4 noti

x1 =  ( (0.284367 - 0.0808549 + 0.29271 - 0.080137) / 2.) * exp(0.99)
x2 = ( (0.284367 - 0.0808549 + 0.276102 - 0.0816263) / 2.) * exp(1.01)

set arrow 2 from a, x1,0 to b, x1,0 lc rgb 'black' lw 4 nohead  back
set arrow 3 from a, -x1,0 to b, -x1,0 lc rgb 'black' lw 4 nohead  back

set output "240710_hrdty_diff-V_g0.01.eps"
fname = "240710_hrdtyG_volch_g0.01"
sp for[i=0:45:8] fname i i w filledcurve lc rgb transparent_grey noti, for[i=0:45:8] fname i i w l lw 4 lc black noti,  'hrdty_m2_bif_e_0.5_k_8_dt_1' every ::::65 u ($1-1):(-($4-$6)*exp($1)):(0) w l lc rgb "#00000000" lw 4 noti, 'hrdty_m2_bif_e_0.5_k_8_dt_1' u (1-$1):(($4-$6)*exp($1)):(0) w l lc rgb "#00000000" lw 4 noti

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

#set output '231018_hrdty-moran_N1000.eps'
#p  '231018_hrdty-moran_V1000_N1000_m3-3-2_num-profile' u 1:(($2-$3)/N) w l lc black lw 4 noti, '231018_hrdty-moran_V50_N1000_m3-3-2_num-profile' u 1:(($2-$3)/N) w l lc black lw 4 dt(2,2) ti 'too var.', '231018_hrdty-moran_V1000_N1000_m3-4-2_num-profile' u 1:(($2-$3)/N) w l lc black lw 4 dt(8,4) ti 'too diff. rep.'

#reset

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



