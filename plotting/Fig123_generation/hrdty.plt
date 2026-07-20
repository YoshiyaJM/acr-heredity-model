### serial dilution inheritance: Fig.1, Fig.2C, Fig.3###
set terminal postscript enhanced color eps "Helvetica" 36
#set terminal postscript enhanced color eps "Times-Roman, 36" 

#### fig1 histgrams
reset
unset key

$DATA << EOD
1  0.48225173297 0
2  0 0.48225173297
EOD

$DATA2 << EOD
1 0.67662300739 0
2 0 0.16558138073
EOD

set tics scale 0

set size 0.75,1.

set border 3
set border lw 8

set output 'fig1-hist.eps'
set xtics ('X_1' 1, 'X_2' 2)
set xr [0:3]
set yr [0:0.8]
unset ytics

set xtics font ",64"

set arrow 1 from 0,0 to 0, 0.8 size character 2, 20 lw 12

set boxwidth  0.5

set style fill solid border lc rgb "black"
p $DATA u 1:2 lw 12  lc 'red' with boxes  noti, $DATA u 1:3 lw 12 lc 'blue' with boxes  noti

set output 'fig1-hist2.eps'
p $DATA2 u 1:2 lw 12  lc 'red' with boxes  noti, $DATA2 u 1:3 lw 12 lc 'blue' with boxes  noti

set output 'fig1-hist3.eps'
p $DATA2 u (3-$1):2 lw 12  lc 'blue' with boxes  noti, $DATA2 u (3-$1):3 lw 12 lc 'red' with boxes  noti


### V-t graph for schematic
reset
set tics scale 2

set xlabel "Time"
#set ylabel "Total volume"
set ylabel "Total dilution"

set key top left
set size 0.9,1.
set xr [0:3]
set yr [0.5:4.5]

set xtics ('0' 0, '{/Symbol D}t' 1, '2{/Symbol D}t' 2, '3{/Symbol D}t' 3)
#set ytics ('V_0' 1, 'mV_0' 2, 'm^2V_0' 3, 'm^3V_0' 4)
set ytics ('1' 1, 'm' 2, 'm^2' 3, 'm^3' 4)

set samples 1000
pa(p,a, dt,v0) = (v0)**(1-a) / (1-a)/dt * ( exp(p*(1-a)*dt) - 1 )  

set output "schematic_Vt_2.eps"
#p 1 + floor(x) lw 12 lc black ti "SD", 1+x lw 12 lc black dt(1,1) ti "CSTR", i = 0 p=1 a=4. dt=1 v0=1 i<x && x<i+1 ?  log( (pa(p,a,dt,v0) * (1-a)* (x-i) + v0**(1-a) )** (1./(1-a))  ) +1+i  : 1/0 lw 12 lc 1 ti "G/D({/Symbol a}=4)", for[i=1:2]  p=1 a=4. dt=1 v0=1 i<x && x<i+1 ?  log( (pa(p,a,dt,v0) * (1-a)* (x-i) + v0**(1-a) )** (1./(1-a))  ) +1+i  : 1/0 lw 12 lc 1 noti
p 1 + floor(x) lw 12 lc black ti "SD", 1+x lw 12 lc black dt(1,1) ti "CSTR", i = 0 p=1 a=4. dt=1 v0=1 i<x && x<i+1 ?  log( (pa(p,a,dt,v0) * (1-a)* (x-i) + v0**(1-a) )** (1./(1-a))  ) +1+i  : 1/0 lw 12 lc 1 ti "GD", for[i=1:2]  p=1 a=4. dt=1 v0=1 i<x && x<i+1 ?  log( (pa(p,a,dt,v0) * (1-a)* (x-i) + v0**(1-a) )** (1./(1-a))  ) +1+i  : 1/0 lw 12 lc 1 noti



### time course for SD
reset

#set xlabel "t"
#set ylabel "x"

set tics font ",72"

set yr [0:0.8]
set ytics 0.4
set xr [90:93]
set xtics ('0' 90, '{/Symbol D}t' 91, '2{/Symbol D}t' 92, '3{/Symbol D}t' 93)

set arrow 1 from 91, 0 to 91, 0.8 lc black lw 20 dt (1,1) nohead
set arrow 2 from 92, 0 to 92, 0.8 lc black lw 20 dt (1,1) nohead

set style line 1 lw 25

set output "hrdty_ts_e_0.5_k_8_dt_1.eps"
#p 'hrdty_ts_e_0.5_k_8_dt_1' u 1:4 w l ls 1 ti "X_1", 'hrdty_ts_e_0.5_k_8_dt_1' u 1:6 w l  ls 1 ti "X_2"
p 'hrdty_ts_e_0.5_k_8_dt_1' u 1:4 w l ls 1 lc 'red' noti, 'hrdty_ts_e_0.5_k_8_dt_1' u 1:6 w l  ls 1 lc 'blue' noti

set output "hrdty_ts_e_0.5_k_8_dt_1-2.eps"
p 'hrdty_ts_e_0.5_k_8_dt_1' u 1:6 w l ls 1 lc 'red' noti, 'hrdty_ts_e_0.5_k_8_dt_1' u 1:4 w l  ls 1 lc 'blue' noti

set arrow 1 from 92, 0 to 92, 0.8 lc black lw 20 dt (1,1) nohead
set arrow 2 from 94, 0 to 94, 0.8 lc black lw 20 dt (1,1) nohead

set xr [90:96]
set xtics ('0' 90, '{/Symbol D}t' 92, '2{/Symbol D}t' 94, '3{/Symbol D}t' 96)

set output "hrdty_ts_e_0.5_k_8_dt_2.eps"
#p 'hrdty_ts_e_0.5_k_8_dt_2' u 1:4 w l ls 1 ti "X_1", 'hrdty_ts_e_0.5_k_8_dt_2' u 1:6 w l dt(3,6) ls 1 ti "X_2"
p 'hrdty_ts_e_0.5_k_8_dt_2' u 1:4 w l ls 1 lc 'red' noti, 'hrdty_ts_e_0.5_k_8_dt_2' u 1:6 w l ls 1 dt(3,3)  lc 'blue' noti


### nullcline and vector flow for SD
reset

set tics scale 2

set termoption enhanced

array A[5] = ['0', '0.25', '0.5', '0.75', '1']
set xr [0:1]
set yr [0.:1]
set xlabel "x_1"
set ylabel "x_2"
set size 0.8,1.

dt = 1
#set title "{/Symbol D}t = 1"

set output "hrdty_nullc_e_0.5_dt_1.eps"
p "hrdty_m2_nulc_e_0.5_k_8_dt_1" u ($4*exp(dt)):($6*exp(dt)) w l lc "#ff8080" lw 10 noti, "hrdty_m2_nulc_e_0.5_k_8_dt_1" u ($6*exp(dt)):($4*exp(dt)) w l lc "#00ffff" lw 10 noti,\
 '-' u ($1):($2) w p pt 7 ps 2.5 lc black noti, '-' u ($1):($2) w p pt 7 ps 2.5 lc black noti, '-' u ($1):($2) w p pt 6 ps 2.5 lw 6 lc black noti 
0.77263, 0.219729
e
0.219729, 0.77263
e
0.48963, 0.48963
e


c = 0.499763

dt = 2
#set title "{/Symbol D}t = 2"

set output "hrdty_nullc_e_0.5_dt_2.eps"
p "hrdty_m2_nulc_e_0.5_k_8_dt_2" u ($4*exp(dt)):($6*exp(dt)) w l lc "#ff8080" lw 10 noti, "hrdty_m2_nulc_e_0.5_k_8_dt_2" u ($6*exp(dt)):($4*exp(dt)) w l lc "#00ffff" lw 10 noti,\
'-' u ($1):($2) w p pt 7 ps 2.5 lc black noti
0.499763 0.499763
e


### Fig.4 ###

#set output "hrdty_fig4.eps"

#set size 2.,2.
#set multiplot layout 2,2


### bifurcation diagram with Delta t 
reset
set tics scale 2
#set size 1.,1.

set xlabel "Interval ({/Symbol D}t)"
set ylabel "Concentration (x)"

set yr [0:1]
set ytics 0.5
set xr [0:2]
set xtics 1

set arrow 1 from 1.38, 0 to 1.38, 1  lc black lw 8 dt (2,2) nohead
set label 1 at 1.38, -0.065  "{/Symbol D}t_c^{sd}"
 
set output "hrdty_bif_k_8.eps"
p 'hrdty_m2_bif_e_0.5_k_8' u 1:($4*exp($1)) w l lc 1 lw 12 noti, 'hrdty_m2_bif_e_0.5_k_8' u 1:($6*exp($1)) w l lc 1 lw 12 noti


### critical Delta t vs epsilon
reset
set tics scale 2
#set size 1.,1.

 
set xlabel "Background rate ({/Symbol e})"
set ylabel "Interval threshold ({/Symbol D}t_c^{sd})"

set xr [0.0:2]
set xtics  1
set yr [0: 5]
set ytics 2.5

set output 'hrdty_c-delta-t_k_8.eps'
p log(8./x/4.) w l lw 12 ti 'theor', 'hrdty_m2_c-delta-t_k_8' ps 1.5 pt 7 ti 'num'


### bifurcation diagram with phi
reset
set tics scale 2
#set size 1.,1.

#set size 1., 1.073
set bmargin 3.2

set xlabel "Dilution rate (@^{\261}{/Symbol f})"
set ylabel "Concentration (x)"

set yr [0:1]
set ytics 0.5
set xr [0:2]
set xtics 1

set arrow 1 from 1.34, 0 to 1.34, 1  lc black lw 8 dt (2,2) nohead
set label 1 at 1.34, -0.065  "{/Symbol f}_c^{sd}"

set output "hrdty_bif_e_0.5_k_8.eps"
p 'hrdty_m2_bif_e_0.5_k_8_dt_1' u 1:($4*exp($1)) w l lc 1 lw 12 ti "{/Symbol D}t = 1", 'hrdty_m2_bif_e_0.5_k_8_dt_1' u 1:($6*exp($1)) w l lc 1 lw 12 noti, \
'hrdty_m2_bif_e_0.5_k_8_dt_2' u 1:($4*exp(2*$1)) w l lc 2 lw 12 ti "  = 2", 'hrdty_m2_bif_e_0.5_k_8_dt_2' u 1:($6*exp(2*$1)) w l lc 2 lw 12 noti


### critical delta t with phi
reset
set tics scale 2
#set size 1.,1.


set yr [0:10]
set xr [0:3]
set xtics 1
set ytics 5
#set size 1., 1.073
set bmargin 3.2

set xlabel "Dilution rate (@^{\261}{/Symbol f})"
set ylabel "Interval ({/Symbol D}t)"

set output "hrdty_c-delta-t_phi-dt.eps"

p 'hrdty_m2_c-delta-t_phi-dt_e_2_k_8' lc 1 pt 7 ti "{/Symbol e} = 2", 'hrdty_m2_c-delta-t_phi-dt_e_1_k_8'  lc 2 pt 7 ti "  = 1", 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' lc 3 pt 7 ti "  = 0.5", 'hrdty_m2_c-delta-t_phi-dt_e_0.25_k_8' lc 4 pt 7 ti "  = 0.25",  log(8/1./4.)/x lc 2 lw 5 noti,  log(8/0.5/4.)/x lc 3 lw 5 noti,  log(8/0.25/4.)/x lc 4 lw 5 noti


#unset multiplot


### growth-division c delta t

set tics front
set border lw 2

set xr [0:2.5]
set xtics 1
set key right outside 
set size 1.3,1.

set yr [0:8]
set ytics 4

cstr = 2.

set arrow 1 from cstr, 0 to cstr, 8 lc black lw 4 nohead front

l = 0
u = cstr

set output "hrdty_c-delta-t_g-d_e_0.5_k_8.eps"
#p 1/0 w l lc black dt (2,2) lw 10 ti "{/Symbol a} = 1   ", 'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_1.5' w l lw 10 ti "   = 1.5", \
 #'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_2' w l lw 10 ti "   = 2   ", \
 # 'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_4' w l lw 10 ti "  = 4   ", \
 #  'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_6' w l lw 10 ti "  = 6   ", \
#'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8'  w l  lc black lw 10 ti "  = {/Symbol \245}  "
p x > l && x < u ? 10. : 1/0 w filledcurves above y=0  lc 'light-gray'  noti , 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' w filledcurves above y=0 lc 'dark-gray'  noti, \
 1/0 w l lc black lw 4 ti "{/Symbol a} = 1",  \
 'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_2' w l lw 10 lc black dt (4,4) ti "   = 2   ", \
  'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_4' w l lw 10 lc black dt (2,2) ti "  = 4   ", \
   'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_6' w l lw 10 lc black dt (1,1) ti "  = 6   ", \
'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8'  w l  lc black lw 10 ti "  = {/Symbol \245}  "

unset key 
set size 0.85,1.

set output "hrdty_c-delta-t_g-d_e_0.5_k_8_wo-key.eps"
#p 1/0 w l lc black dt (2,2) lw 10 ti "{/Symbol a} = 1   ",  'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_1.5' w l lw 10 ti "   = 1.5", \
 #'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_2' w l lw 10 ti "   = 2   ", \
  #'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_4' w l lw 10 ti "  = 4   ", \
 #  'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_6' w l lw 10 ti "  = 6   ", \
#'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8'  w l  lc black lw 10 ti "SD   "
p x > l && x < u ? 10. : 1/0 w filledcurves above y=0  lc 'light-gray'  noti , 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' w filledcurves above y=0 lc 'dark-gray'  noti, \
 1/0 w l lc black lw 4 ti "{/Symbol a} = 1",  \
 'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_2' w l lw 10 lc black dt (4,4) ti "   = 2   ", \
  'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_4' w l lw 10 lc black dt (2,2) ti "  = 4   ", \
   'hrdty_m2_c-delta-t_g-d_phi-dt_e_0.5_k_8_a_6' w l lw 10 lc black dt (1,1) ti "  = 6   ", \
'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8'  w l  lc black lw 10 ti "  = {/Symbol \245}  "

set output "hrdty_c-delta-t_g-d_e_0.5_k_8_wo-gd.eps"
p x > l && x < u ? 10. : 1/0 w filledcurves above y=0  lc 'light-gray'  noti , 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' w filledcurves above y=0 lc 'dark-gray'  noti, \
 1/0 w l lc black lw 4 ti "{/Symbol a} = 1",  \
'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8'  w l  lc black lw 10 ti "  = {/Symbol \245}  "

set key right top

unset arrow 1
set output "hrdty_c-delta-t_g-d_e_0.5_k_8_only-key.eps"
#p 1/0 w l lc black dt (2,2) lw 10 ti "{/Symbol a} = 1   ", 1/0 w l lw 10 ti "   = 1.5", \
#1/0 w l lw 10 ti "   = 2   ", \
 #1/0 w l lw 10 ti "  = 4   ", \
#1/0 w l lw 10 ti "  = 6   ", \
#1/0 w l  lc black lw 10 ti "  = {/Symbol \245}  "
p  1/0 w l lc black lw 4 ti "{/Symbol a} = 1",  \
 1/0 w l lw 10 lc black dt (4,4) ti "   = 2   ", \
 1/0 w l lw 10 lc black dt (2,2) ti "  = 4   ", \
1/0 w l lw 10 lc black dt (1,1) ti "  = 6   ", \
1/0   w l  lc black lw 10 ti "  = {/Symbol \245}  "

