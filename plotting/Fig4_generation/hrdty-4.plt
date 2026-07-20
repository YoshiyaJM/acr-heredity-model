### serial dilution inheritance ###
set terminal  postscript enhanced color eps "Helvetica" 36

### stochastic first passage time

set tics scale 2

set xlabel "Dilution rate (@^{\261}{/Symbol f})"
set ylabel "Transition time"

set log y
set format y "10^{%L}"

set yr [:1e5]

#set size 1., 1.073

set bmargin 3.2

h = 2e3

a = 0.71
b = 1.33
#set arrow 1 from a, 1 to a, h lc black dt(4,4) lw 4 nohead
set arrow 2 from b, 1 to b, h lc black lw 4 nohead

set output "hrdty_tt_e_0.5_k_8.eps"
#p for[i=1:6] sprintf("hrdty_tt_e_0.5_k_8_dt_1_v_%d", 50 * 2**(i-1) ) w lp lw 6 ps 1.5 ti (i==1) ? sprintf("V =   %d", 50 * 2**(i-1)) : sprintf("%d", 50 * 2**(i-1)), for[i=1:6] sprintf("hrdty_tt_e_0.5_k_8_dt_2_v_%d", 50 * 2**(i-1) ) w lp lw 6 dt(4,4) lc i pt i ps 1.5 noti, 
#p for[i=2:6:2] sprintf("hrdty_tt_e_0.5_k_8_dt_1_v_%d", 50 * 2**(i-1) ) w lp lw 6 lc i pt i ps 1.5 ti (i==2) ? sprintf("V =   %d", 50 * 2**(i-1)) : sprintf("%d", 50 * 2**(i-1)), for[i=2:6:2] sprintf("hrdty_tt_e_0.5_k_8_dt_2_v_%d", 50 * 2**(i-1) ) w lp lw 6 dt(4,4) lc i pt i ps 1.5 noti#, 2,4
p for[i=1:3] sprintf("hrdtyG_tt_e_0.5_k_8_V_%d_dt_1.0", 50 * 10**(i-1) ) w lp lw 6 lc i pt i ps 1.5 ti (i==1) ? sprintf("V = %d", 50 * 10**(i-1) ) : sprintf("&{V = }%d", 50 * 10**(i-1) )


set key right bottom

set xtics 500

#set size 1.,1.
unset bmargin

unset arrow 1
unset arrow 2

set xlabel "Volume (V)"

set key top left

set colorsequence classic

set output "hrdty_tt-V_e_0.5_k_8.eps" 
p 'hrdtyG_tt-V_e_0.5_k_8_dt_1' w lp lw 6 ps 1.5 lc 1 pt 1 ti "{/Symbol D}t=1.0",\
 'hrdtyG_tt-V_e_0.5_k_8_dt_1.5' w lp lw 6 ps 1.5 lc 2 pt 2 ti "&{{/Symbol D}t=}1.5",\
  'hrdtyG_tt-V_e_0.5_k_8_dt_2' w lp lw 6 ps 1.5 lc 3 pt 3  ti "&{{/Symbol D}t=}2.0"

set colorsequence default


set key above vertical maxrows 2 width -3 samplen 3

  set yr [10:2e4]
  
set output "hrdty_asy_tt_e_0.5_k_8_dt_1.eps" 
p 'hrdty_tt_e_0.5_k_8_V_50_dt_1_i_0.25-2' w lp lw 6 ps 1.5 lc 1 pt 1 ti "T_{1{/Symbol \256}2}({/Symbol i}=0.25)",\
 'hrdty_tt_e_0.5_k_8_V_50_dt_1_i_0.25-1' w lp lw 6 ps 1.5 lc 2 pt 2 ti "T_{2{/Symbol \256}1}({/Symbol i}=0.25)",\
  'hrdty_tt_e_0.5_k_8_V_50_dt_1_i_0.5-2' w lp lw 6 ps 1.5 lc 1 pt 1 dt (4,4) ti "T_{1{/Symbol \256}2}({/Symbol i}=0.50)", \
  'hrdty_tt_e_0.5_k_8_V_50_dt_1_i_0.5-1' w lp lw 6 ps 1.5 lc 2 pt 2 dt (4,4) ti "T_{2{/Symbol \256}1}({/Symbol i}=0.50)"
### Here, the parameter i (iota) on the data should be read as half of the real values ( i_0.25 -> i_0.5)


### stochastic time series
reset

set tics scale 2

set xlabel "Time (t)"
set ylabel "Concentration (x)"

set xr [0:10]
set xtics 5
set yr [0:1]
set ytics 0.5

set output "hrdty_m2-sto_ts_dt_0.5_e_0.5_k_8.eps"
p 'hrdty_m2-sto_ts_dt_0.5_e_0.5_k_8' u ($1-10):4 w l lw 6 lc "red" ti "x_1", 'hrdty_m2-sto_ts_dt_0.5_e_0.5_k_8' u ($1-10):6 w l  lw 6 lc "blue" ti "x_2"

### sochastic bifurcation diagram
reset 
set tics scale 2


set xlabel "Averaged interval ({/Symbol \341}{/Symbol D}t{/Symbol \361})"
set ylabel "Concentration ({/Symbol \341}x{/Symbol \361})"

set xr [0:1]
set xtics 0.5
set yr [0:1]
set ytics 0.5

set output "hrdty_m2-sto_bif.eps"
p 'hrdty_m2-sto_bif_e_0.5_k_8' u 1:5 w lp pt 7 lc 1 lw 6 ti '{/Symbol e} = 0.5', 'hrdty_m2-sto_bif_e_0.5_k_8' u 1:7 w lp pt 7 lc 1 lw 6 noti, 'hrdty_m2-sto_bif_e_1_k_8' u 1:5 w lp pt 7 lc 2 lw 6 ti '   =   1', 'hrdty_m2-sto_bif_e_1_k_8' u 1:7 w lp pt 7 lc 2 lw 6 noti



### stochastic histgram
reset
set tics scale 2

 bin(x,width)=width*floor(x/width)  
binwidth=0.02    

set xlabel "Concentration"
set ylabel "Frequency"





