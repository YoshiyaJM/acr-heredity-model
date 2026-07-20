### serial dilution inheritance: figures for Azoarcus 2 ###
set terminal postscript enhanced color eps "Helvetica" 36

reset
### nullcline and vector flow for SD

set termoption enhanced

array A[5] = ['0', '0.25', '0.5', '0.75', '1']
set xr [0:1]
set yr [0.:1]
set xlabel "x_1"
set ylabel "x_2"
set size 0.8,1.1


n=3
b=0.98
dt = 2

#set output "Azo2_nullc_k_2.5_e_0.5_dt_2.eps"
#p "Azo2_nullc_k_2.5_e_0.5_dt_2" u ($4*exp(dt)):($6*exp(dt)) w l lc "red" lw 10 noti, "Azo2_nullc_k_2.5_e_0.5_dt_2" u ($6*exp(dt)):($4*exp(dt)) w l lc "blue" lw 10 noti


dt = 1

set title "{/Symbol D}t = 1"

#set output "Azo2_nullc_k_2.5_e_0.5_dt_1.eps"
#p "Azo2_nullc_k_2.5_e_0.5_dt_1" u ($4*exp(dt)):($6*exp(dt)) w l lc "red" lw 10 noti, "Azo2_nullc_k_2.5_e_0.5_dt_1" u ($6*exp(dt)):($4*exp(dt)) w l lc "blue" lw 10 noti


#set point 1 0.151039, 0.0369017 w p pt 7 ps 2 
#set point 2 0.0369017, 0.151039 w p pt 7 ps 2 

set style line 1 lw 10 lc "#ff8080" 
set style line 2 lw 10 lc "#00ffff" 

set title "{/Symbol D}t = 1.5"

dt = 1.5
set output "Azo2_nullc_k_2.5_e_0.25_b_0.1_dt_1.5.eps"
p "Azo2_nullc_k_2.5_e_0.25_b_0.1_dt_1.5" u ($4*exp(dt)):($6*exp(dt)) w l ls 1 noti, "Azo2_nullc_k_2.5_e_0.25_b_0.1_dt_1.5" u ($6*exp(dt)):($4*exp(dt)) w l ls 2 noti,\
 '-' u ($1*exp(dt)):($2*exp(dt)) w p pt 7 ps 2.5 lc black noti, '-' u ($1*exp(dt)):($2*exp(dt)) w p pt 7 ps 2.5 lc black noti, '-' u ($1*exp(dt)):($2*exp(dt)) w p pt 6 ps 2.5 lw 6 lc black noti 
0.151039, 0.0369017
e
0.0369017, 0.151039
e
0.0886243 0.0886243
e

set title "{/Symbol D}t = 3"

dt = 3.
set output "Azo2_nullc_k_2.5_e_0.25_b_0.1_dt_3.0.eps"
p "Azo2_nullc_k_2.5_e_0.25_b_0.1_dt_3.0" u ($4*exp(dt)):($6*exp(dt)) w l ls 1 noti, "Azo2_nullc_k_2.5_e_0.25_b_0.1_dt_3.0" u ($6*exp(dt)):($4*exp(dt)) w l ls 2 noti, \
'-' u ($1*exp(dt)):($2*exp(dt)) w p pt 7 ps 2.5 lc black noti
0.0240101 0.0240101
e

### Azoarcus bifurcation diagram with dt
reset
set tics scale 2

set xlabel "Interval ({/Symbol D}t)"
set ylabel "Concentration (x)"
set xtics 2
set ytics 0.5
set xr [0:4]
set yr [0:1]

##00429d,#2e59a8,#4771b2,#5d8abd,#73a2c6,#8abccf,#a5d5d8,#c5eddf,#ffffe0

set style line 1 lw 8 lc "#a5d5d8"
set style line 2 lw 8 lc "#73a2c6"
set style line 3 lw 8 lc "#4771b2"
set style line 4 lw 8 lc "#00429d"
 
set output "Azo2-bif-w-dt_k_2.5.eps"
p for [i=1:3] sprintf("Azo2_bif_k_2.5_e_%.2f", i*0.25) u 1:($4*exp($1)) w l ls i noti, for [i=1:3] sprintf("Azo2_bif_k_2.5_e_%.2f", i*0.25) u 1:($6*exp($1)) w l ls i ti i==1 ? sprintf("{/Symbol e} = %.2f",i*0.25) : sprintf("   = %.2f",i*0.25)


### Azoarcus c-delta-t with epsilon
reset
set tics scale 2
 
set xlabel "Background rate ({/Symbol e})"
set ylabel "Critical interval ({/Symbol D}t_c)"
set xtics 0.25
set ytics 3
set xr [0:0.5]
set yr [0:6]

a = 3.015
#set output "Az-wac_c_delta_t.eps"
#p 'Az-wac_c_delta_t' w p ps 2. pt 7 noti,  log ( 1 + 5. / 2. / x  ) *2 - a w l lw 4 lc black noti


### Azoarcus bifucation diagram with phi
reset
set tics scale 2
set bmargin 3.2

set xlabel "Dilution rate (@^{\261}{/Symbol f})"
set ylabel "Concentration (x)"

set yr [0:1]
set ytics 0.5
set xr [0:2]
set xtics 1


set key right outside 
set size 1.2,1.

set style line 1 lw 8 lc "#a5d5d8"
set style line 2 lw 8 lc "#73a2c6"
set style line 3 lw 8 lc "#4771b2"
set style line 4 lw 8 lc "#00429d"

#set output "Azo2-bif-w-phi_k_2.5.eps"
#p for [i=1:4] sprintf("Azo2_cdt-phi_k_5.0_e_%.2f", i*0.25) u 1:($4*exp($1*i)) w l ls i noti, for [i=1:4] sprintf("Azo2_cdt-phi_k_5.0_e_%.2f", i*0.25) u 1:($6*exp($1*i)) w l ls i ti i==1 ? sprintf("{/Symbol e} = %f",i*0.25) : ti sprintf("   = %f",i*0.25)
#p for[i=1:6] sprintf("Az_N2_bif_phi_e_0.1_k_5_dt_%d", i) u 1:($4*exp($1*i)) w l lw 6 lc i noti, i = 1 sprintf("Az_N2_bif_phi_e_0.1_k_5_dt_%d", i) u 1:($6*exp($1*i)) w l lw 6 lc i ti sprintf("{/Symbol D}t = %d",i),  for[i=2:6] sprintf("Az_N2_bif_phi_e_0.1_k_5_dt_%d", i) u 1:($6*exp($1*i)) w l lw 6 lc i ti sprintf("   = %d",i)



### Azoarcus growth-division c delta t
reset
set tics scale 2

set yr [0:8]
set xr [0:1.5]
set xtics 0.5
set ytics 4
set bmargin 3.2

set xlabel "Dilution rate (@^{\261}{/Symbol f})"
set ylabel "Interval ({/Symbol D}t)"


set key right 
#outside 
#set size 1.4,1.

set style line 1 lw 8 lc "#a5d5d8"
set style line 2 lw 8 lc "#73a2c6"
set style line 3 lw 8 lc "#4771b2"
set style line 4 lw 8 lc "#00429d"

set output "Azo2_cdt_k_2.5.eps"
p for [i=1:4] sprintf("Azo2_cdt-phi_k_2.5_e_%.2f", i*0.25) w l ls i lw 8 ti i==1 ? sprintf("{/Symbol e} = %.2f",i*0.25) : sprintf("   = %.2f",i*0.25)


### Azoarcus m - dt diagram reversible

unset bmargin

set yr [0:10]
set xr [1:20]
set xtics (1,10,20)
set ytics 5

#a = 6.75
#b = 4

a = 2.5
b = 11

c = 2
d = 5

#set arrow 1 from a, (c+d)/2. to b, (c+d)/2. lw 6 lc "grey" heads
#set arrow 2 from (a+b)/2., c to (a+b)/2., d lw 6 lc "grey"  heads

#set arrow 3 from a, (c+d)/2. -1. to a, (c+d)/2.+1. lw 4 lc "grey" nohead
#set arrow 4 from b, (c+d)/2. -1. to b, (c+d)/2.+1. lw 4 lc "grey" nohead
#set arrow 5 from (a+b)/2.-1, c to (a+b)/2.+1, c lw 6 lc "grey"  nohead
#set arrow 6 from (a+b)/2.-1, d to (a+b)/2.+1, d lw 6 lc "grey"  nohead



set xlabel "Dilution factor (m)"
set ylabel "Interval ({/Symbol D}t)"

set key center top

set output "Azo2-rev_cdt-m_e_0.25_k_2.5.eps"
p "Azo2_cdt-phi_k_2.5_e_0.25" u (exp($1*$2)):2 w l lw 8 lc black ti "b = 0.00", for [i=1:3] sprintf("Azo2_cdt-phi_k_2.5_e_0.25_b_%.2f", 0.05* 2**(i-1)) u (exp($1*$2)):2 w l lw 8 ti sprintf("   = %.2f", 0.05 * 2**(i-1))


set xr [0:1.3]
set xtics .5
set xlabel "Dilution rate (@^{\261}{/Symbol f})"

set bmargin 3.2

set key right top inside
set size 1.0 , 1.0

set output "Azo2-rev_cdt-phi_e_0.25_k_2.5.eps"
p "Azo2_cdt-phi_k_2.5_e_0.25" w l lw 8 lc black ti "b = 0.00", for [i=1:3] sprintf("Azo2_cdt-phi_k_2.5_e_0.25_b_%.2f", 0.05* 2**(i-1)) w l lw 8 ti sprintf("   = %.2f", 0.05 * 2**(i-1))

l = 0.23
u = 1.11

set tics front
#set size 1.4,1.
#set key right outside 

set arrow 1 from l+0.004, 0 to l+0.004, 10 lc black lw 4 nohead front
set arrow 2 from u-0.004, 0 to u-0.004, 10 lc black lw 4 nohead front


set output "Azo2-rev_cdt-phi_e_0.25_k_2.5_b_0.1.eps"
#p "Azo2_cdt-phi_k_2.5_e_0.25" w l lw 8 dt (2,2) lc black ti "{/Symbol e} = 0.00", for [i=1:3] sprintf("Azo2_cdt-phi_k_2.5_e_0.25_b_%.2f", 0.05* 2**(i-1)) w l lw 8 ti sprintf("   = %.2f", 0.05 * 2**(i-1))
p x > l && x < u ? 10. : 1/0 w filledcurves above y=0  lc 'light-gray'  noti , 'Azo2_cdt-phi_k_2.5_e_0.25_b_0.10' w filledcurves above y=0 lc 'dark-gray'  noti , 'Azo2-gd_cdt-phi_k_2.5_e_0.25_b_0.10_a_2' w l lw 8 lc black dt(4,4) ti "GD({/Symbol a} = 2)",  'Azo2-gd_cdt-phi_k_2.5_e_0.25_b_0.10_a_4' w l lw 8 lc black dt(2,2) ti "GD({/Symbol a} = 4)",  'Azo2_cdt-phi_k_2.5_e_0.25_b_0.10' w l lw 8 lc black ti "SD" #" = {/Symbol \245}"

####
reset

set terminal postscript enhanced color eps "Helvetica" 28

set size 1., 1.0


set ylabel "Difference (x_1-x_2)"
set xlabel "Time"

set yr [-1:1]
set ytics 0.5

set xr [0:10]
set xtics 3

set  style line 1 pt 5 dt (2,2) lw 6  ps 2.5  # shorter dt
set  style line 2  pt 7 dt (2,2) lw 6  ps 2.5  # longer dt
set  style line 3 pt 7 dt (2,2) lw 6  ps 2.5
  
 set output 'fig7c-legends.eps'
 p 1/0 w lp ls 2 lc "black" ti 'model B({/Symbol D}t=1.5)',  1/0  w lp ls 1 lc 'black' ti 'model B({/Symbol D}t=3.0)',\
1/0  w lp ls 3 lc 'gray' ti 'model A({/Symbol D}t=1.5)'


set size 1.25,1.

set xr [0:15]
set xtics 3

set output 'fig7c.eps'
 p  'Azo2-ts_e_0.25_k_2.5_b_0.1_dt_1.5-p' u 1:(($4-$6)*exp(1.5)) w lp ls 2 lc "black" noti,  'Azo2-ts_e_0.25_k_2.5_b_0.1_dt_3-p' u 1:(($4-$6)*exp(3)) w lp ls 1 lc 'black' noti,\
 'Azo2-ts_e_0.25_k_2.5_b_0.1_dt_1.5-p' u 1:(($6-$4)*exp(1.5)) w lp ls 2 lc 'black' noti,  'Azo2-ts_e_0.25_k_2.5_b_0.1_dt_3-p' u 1:(($6-$4)*exp(3)) w lp ls 1 lc 'black' noti,\
  'Azo0-ts_e_0.25_k_2.5_b_0.1_dt_1.5-p' u 1:(($4-$6)*exp(1.5)) w lp ls 3 lc 'gray' noti, 'Azo0-ts_e_0.25_k_2.5_b_0.1_dt_1.5-p' u 1:(($6-$4)*exp(1.5)) w lp ls 3 lc 'gray' noti, 0 w l lw 6 dt (2,2) lc black noti

set size 0.75,1.

set xr [15:100]
set xtics 50


set output 'fig7c-2.eps'
rep


###Azoarcus asymmetric bifurcation
reset
set tics scale 2

set xlabel "Interval ({/Symbol D}t)"
set ylabel "Concentration (x)"
set xtics 2
set ytics 0.5
set xr [0:4]
set yr [0:1]

##00429d,#2e59a8,#4771b2,#5d8abd,#73a2c6,#8abccf,#a5d5d8,#c5eddf,#ffffe0

set style line 1 lw 8 lc "blue"
set style line 2 lw 8 lc "red" 

set output "Azo_asym_bif_k_2.5_e_0.25_b_0.1.eps"
p 'Azo2_bif_k_2.5_e_0.25_b_0.1' u 1:($4*exp($1)) w l lw 8 lc "dark-grey" ti "{/Symbol i} =        0", 'Azo2_bif_k_2.5_e_0.25_b_0.1' u 1:($6*exp($1)) w l lw 8 lc "dark-grey" noti,\
    'Azo2_bif_asym_k_2.5_e_0.25_i_0.1_b_0.1_1' i 0 u 1:($4*exp($1)) w l ls 2 ti "      = 0.1 (X_1)", 'Azo2_bif_asym_k_2.5_e_0.25_i_0.1_b_0.1_1' i 0 u 1:($6*exp($1)) w l ls 1  ti "      = 0.1 (X_2)",\
    'Azo2_bif_asym_k_2.5_e_0.25_i_0.1_b_0.1_2' i 0 u 1:($6*exp($1)) w l ls 2 noti, 'Azo2_bif_asym_k_2.5_e_0.25_i_0.1_b_0.1_2' i 0 u 1:($4*exp($1)) w l ls 1 noti

### Azoarcus asymmetric c-delta t
reset
set tics scale 2
 
#set xlabel "Background rate ({/Symbol e})"

set bmargin 3.2

set xlabel "Dilution rate (@^{\261}{/Symbol f})"
set ylabel "Critical Interval ({/Symbol D}t_c^{sd})"
set xtics 0.5
set xr [0: 1.5]

set yr [0:5]
set ytics 2.5

set output "Azo2_cdt-phi_k_2.5_e_0.25_b_0.10.eps"
 
set style line 2  lc "#a5d5d8"
set style line 4  lc "#73a2c6"
set style line 6  lc "#4771b2"
 
p 'Azo2_cdt-phi_k_2.5_e_0.25_b_0.10' w p ps 2. pt 7 lc "grey" ti "{/Symbol i} =    0",\
    'Azo2_cdt-phi_k_2.5_e_0.25_i_0.1_b_0.1' i 0 w p ps 2. pt 7 lc "#a5d5d8" ti "      = 0.1",\
    'Azo2_cdt-phi_k_2.5_e_0.25_i_0.2_b_0.1' i 0 w p ps 2. pt 7 lc "#73a2c6" ti "      = 0.2",\
    'Azo2_cdt-phi_k_2.5_e_0.25_i_0.4_b_0.1' i 0 w p ps 2. pt 7 lc "#4771b2" ti "      = 0.4"

