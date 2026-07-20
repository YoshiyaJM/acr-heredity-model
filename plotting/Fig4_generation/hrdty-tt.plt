### serial dilution inheritance: Fig.4 ###
set terminal postscript enhanced color eps "Helvetica" 36


set tics front
set border lw 2

set xr [0:2.]
set xtics 1

set yr [0.:8]
set ytics 4

cstr = 2.

set format cb "10^{%L}"
set log cb

l = 0
u = cstr

set xlabel "Dilution rate (@^{\261}{/Symbol f})"
set ylabel "Interval ({/Symbol D}t)"

set cblabel "Trans. time per Gen. (T/{/Symbol D}t)"
#_{1{/Symbol \256}2}

set pm3d map
set parametric

set size 0.8,1.0
#set size 1.2,1.0

#set palette model HSV
set palette rgb 33,13,10
#set palette rgb 21,22,23

#set key textcolor rgb 'dark-yellow'

#set output "hrdty-tt-pd_e_0.5_k_8_V_25~.eps"
#sp "pd50" u 2:1:3 noti, 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' u 1:2:0.0 w l lc 'black' lw 8 noti
#sp "pd25" u 2:1:($3/$1*2) noti, 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' u 1:2:0.0 w l lc 'black' lw 8 noti,  'tt-contour_V25' u 2:1:0.0 w lp ps 1.5 lc 'black' lw 8 dt(4,4) noti
#sp "pd25" u 2:1:($3/exp($1*$2)) noti, 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' u 1:2:0.0 w l lc 'black' lw 8 noti,  'tt-contour_V25' u 2:1:0.0 w lp ps 1.5 lc 'black' lw 8 dt(4,4) noti


set output "hrdty-tt-pd_e_0.5_k_8_V_500.eps"
sp "pd500" u 2:1:($3/$1) noti, 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' u 1:2:0.0 w l lc 'black' lw 8 noti

set output "hrdty-tt-pd_e_0.5_k_8_V_50.eps"
sp "pd50" u 2:1:($3/$1) noti, 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' u 1:2:0.0 w l lc 'black' lw 8 noti,\
'tt-contour_V50' i 0 u 2:1:0.0 w l lc 'black' lw 8 dt(4,4) ti 'T=10&{^1}',\
'tt-contour_V50' i 1 u 2:1:0.0 w l lc 'black' lw 8 dt(2,2) ti '&{T=}10^2',\
'tt-contour_V50' i 2 u 2:1:0.0 w l lc 'black' lw 8 dt(1,1) ti '&{T=}10^3',\
'-' w p lc black  ps 2 pt 5 noti, '-' w p lc black  ps 2 pt 7 noti, '-' w p lc black  ps 2 pt 9 noti
1 1 0
e
1 1.5 0
e
1 2.0 0
e


#,\
#'tt-contour_V50' i 0u 2:1:0.0 w l lc 'black' lw 8 dt(4,4) ti 'T=10&{^1}',\
#'tt-contour_V50' i 1 u 2:1:0.0 w l lc 'black' lw 8 dt(2,2) ti '&{T=}10^2',\
#'tt-contour_V50' i 2 u 2:1:0.0 w l lc 'black' lw 8 dt(1,1) ti '&{T=}10^3'

#exp($1*$2)

#### time course ####
reset
set terminal postscript enhanced color eps "Helvetica" 36

set tics scale 2

T = 212
V = 50

set size 1., 0.75

set xr [0:30]
set yr [0:1]
set ytics 0.5
set xtics 10

set xlabel "Time"
set ylabel "Concentration (x)"

fn = 'hrdty_ts_e_0.5_k_8_T_1_V50'

a = 213 - T
b =  235.262 - T
set arrow from a, 0.9 to b, 0.9 heads back nofilled lt 3 lw 8 lc black size screen 0.008,90.000,90.000

set label 1 "T_{2{/Symbol \256}1}" at (a+b)/2.-2., 0.9 + 0.1

set linestyle 1 lw 5 lc 'red'
set linestyle 2 lw 5 lc 'blue'

set output 'hrdty_ts_e_0.5_k_8_T_1_V50.eps'
p  fn u ($1-T):($3/V) w l ls 1 noti, fn u ($1-T):($4/V) w l ls 2 noti



