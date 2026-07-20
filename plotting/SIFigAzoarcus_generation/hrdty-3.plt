### serial dilution inheritance: figures for 2steps ###
set terminal postscript enhanced color eps "Helvetica" 36


### 2 steps c-delta-t with epsilon
reset
set tics scale 2
 
set xlabel "Background rate ({/Symbol e})"
set ylabel "Critical interval ({/Symbol D}t_c^{sd})"
set xtics 0.25
set ytics 3
set xr [0:0.5]
set yr [0:6]

a = 3.015
set output "Az-wac_c_delta_t.eps"
p 'Az-wac_c_delta_t_k_5' w p ps 2. pt 7 noti,  log ( 1 + 5. / 2. / x  ) *2 - a w l lw 4 lc black noti


### Azoarcus scalling N reaction steps
reset
set tics scale 2

set xr [0:1600]
set xtics 800
set yr [8.5:12.5]
set ytics 2

set xlabel "Catalytic strength ({/Symbol k})"
set ylabel "Critical interval ({/Symbol D}t_c^{sd})"

set output "Az_N2_c-delta-t_long.eps"
b = 1.0687
p 'Az_N2_c-delta-t_e_0.1-4'  ev 3 w p pt 7 ps 2 noti, 1.5*log(1+x/2./0.1) - b  w l lw 4 lc black noti



