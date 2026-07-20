### serial dilution inheritance: girures in Appendix Sec. ?###
set terminal postscript enhanced color eps "Helvetica" 36
set tics scale 2

### critical delta t with phi when reversible 

set yr [0:8]
set ytics 4
set xr [0:2.5]
set xtics 1

set xlabel "Dilution rate (@^{\261}{/Symbol f})"
set ylabel "Interval ({/Symbol D}t)"

#set key right outside 
#set size 1.4,1.
set key right top
#set size 0.85, 1.
#set size 0.85, 1.073
set bmargin 3.2

set output "hrdty-rev_c-delta-t_phi-dt.eps"
p 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' u 1:2 w l lw 10 lc black ti "b  =        0",\
'hrdty_m2-rev_c-delta-t_phi-dt_e_0.5_k_8_r_0.025'  u 1:2 w l lw 10 ti " = 0.025",\
'hrdty_m2-rev_c-delta-t_phi-dt_e_0.5_k_8_r_0.05'  u 1:2  w l lw 10 ti " =   0.05",\
'hrdty_m2-rev_c-delta-t_phi-dt_e_0.5_k_8_r_0.1'  u 1:2  w l lw 10 ti " =     0.1" 

set key invert
set output "hrdty_rev_c-delta-t_phi-dt_e_0.5_k_8_b_0.1.eps"
p  'hrdty_rev_phi-cdt_step_e_0.5_k_8_b_0.1_g_0.25' w l  lw 8 lc 4 dt(2,2) ti "&{Step ({/Symbol t}}=0.25)",\
   'hrdty_rev_phi-cdt_step_e_0.5_k_8_b_0.1' w l  lw 8 lc 3 dt(2,2) ti "Step ({/Symbol t}=0.5)",\
    'hrdty_rev_phi-cdt_gd_e_0.5_k_8_b_0.1_a_4' w l  lw 8 lc 2 ti "&{GD ({/Symbol a}}=4)",\
   'hrdty_rev_phi-cdt_gd_e_0.5_k_8_b_0.1_a_2' w l  lw 8 lc 1 ti "GD ({/Symbol a}=2)",\
   'hrdty_rev_phi-cdt_sd_e_0.5_k_8_b_0.1' w filledcurves lc 'light-grey' noti,\
'hrdty_rev_phi-cdt_sd_e_0.5_k_8_b_0.1' w l lw 12 lc black ti "SD"

#set output "hrdty_rev_c-delta-t_phi-dt_e_0.5_k_8_b_0.1.eps"
#p 'hrdty_rev_phi-cdt_sd_e_0.5_k_8_b_0.1' w l lw 12 lc black ti "SD", \
# 'hrdty_rev_phi-cdt_gd_e_0.5_k_8_b_0.1_a_2' w l  lw 8 lc 1 ti "GD ({/Symbol a}=2)",\
 # 'hrdty_rev_phi-cdt_gd_e_0.5_k_8_b_0.1_a_4' w l  lw 8 lc 2 ti "&{GD} ({/Symbol a}=4)",\
 #'hrdty_rev_phi-cdt_step_e_0.5_k_8_b_0.1' w l  lw 8 lc 3 dt(2,2) ti "Step ({/Symbol t}=0.5)",\
  #'hrdty_rev_phi-cdt_step_e_0.5_k_8_b_0.1_g_0.25' w l  lw 8 lc 4 dt(2,2) ti "&{step}({/Symbol t}=0.25)"

set yr [0:6]
set xr [0:2.5]
set xtics 1
set ytics 3

set xlabel "Dilution rate (@^{\261}{/Symbol f})"
set ylabel "Interval ({/Symbol D}t)"

#set output "hrdty_rev_c-delta-t_phi-dt_b_0.1.eps"

#p  'hrdty_m2_c-delta-t_phi-dt_e_1_k_8'  lc 2 pt 7 ti "  = 1", 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' lc 3 pt 7 ti "  = 0.5", 'hrdty_m2_c-delta-t_phi-dt_e_0.25_k_8' lc 4 pt 7 ti "  = 0.25", 'hrdty_m2-rev_c-delta-t_phi-dt_e_1_k_8_r_0.1'  lc 2 pt 5 ti "  = 1", 'hrdty_m2-rev_c-delta-t_phi-dt_e_0.5_k_8_r_0.1' lc 3 pt 5 ti "  = 0.5", 'hrdty_m2-rev_c-delta-t_phi-dt_e_0.25_k_8_r_0.1' lc 4 pt 5 ti "  = 0.25"




### nullclines in asymmetric case  ###
reset

set tics scale 2

set termoption enhanced

array A[5] = ['0', '0.25', '0.5', '0.75', '1']
set xr [0:1]
set yr [0.:1]
set xlabel "x_1"
set ylabel "x_2"
set size 0.8,1.1

dt = 1

set style line 1 lc "#ff8080" lw 10
set style line 2 lc "#00ffff" lw 10

set title "{/Symbol i} = 0.5"

set output "hrdty_asym_nullc_e_0.5_k_8_i_0.5.eps"
p "hrdty_nulc_e_0.5_k_8_i_0.5-1" u ($4*exp(dt)):($6*exp(dt)) w l ls 1 noti, "hrdty_nulc_e_0.5_k_8_i_0.5-2" u ($6*exp(dt)):($4*exp(dt)) w l ls 2 lw 10 noti,\
 '-' u ($1):($2) w p pt 7 ps 2.5 lc black noti, '-' u ($1):($2) w p pt 7 ps 2.5 lc black noti, '-' u ($1):($2) w p pt 6 ps 2.5 lw 6 lc black noti 
0.2025796623787904, 0.7920531872587874
e
0.7452814440476628, 0.2450906001337053
e
0.5525764475152632, 0.42849063083116534
e

set title "{/Symbol i} = 1"

set output "hrdty_asym_nullc_e_0.5_k_8_i_1.eps"
p "hrdty_nulc_e_0.5_k_8_i_1-1" u ($4*exp(dt)):($6*exp(dt)) w l ls 1 noti, "hrdty_nulc_e_0.5_k_8_i_1-2" u ($6*exp(dt)):($4*exp(dt)) w l ls 2 noti,\
 '-' u ($1):($2) w p pt 7 ps 2.5 lc black noti
 0.18946080398903212, 0.806375077547666
e

set title "{/Symbol i} = 2"

set output "hrdty_asym_nullc_e_0.5_k_8_i_2.eps"
p "hrdty_nulc_e_0.5_k_8_i_2-1" u ($4*exp(dt)):($6*exp(dt)) w l ls 1 noti, "hrdty_nulc_e_0.5_k_8_i_2-2" u ($6*exp(dt)):($4*exp(dt)) w l ls 2 noti,\
 '-' u ($1):($2) w p pt 7 ps 2.5 lc black noti
0.1697111318255773, 0.8277769382398575
e

### bifurcation in asymmetric case ###
reset

set xlabel "Interval ({/Symbol D}t)"
set ylabel "Concentration (x)"
set xtics 1
set ytics 0.5
set xr [0:3]
set yr [0:1]

set style line 1 lw 8 lc "blue" #"#a5d5d8"
set style line 2 lw 8 lc "red" #"#ddc19e" 
set style line 3 lw 8 lc "#e38c63"
set style line 5 lw 8 lc "#e34a26"

set arrow 1 from 0.99, 0 to 0.99, 1  lc black lw 8 dt (2,2) nohead
set label 1 at 0.995, 0.07  "{/Symbol D}t_c^{sd}"

set output "hrdty_asym_bif_e_0.5_k_8_i_1.eps"
p 'hrdty_m2_bif_e_0.5_k_8' u 1:($4*exp($1)) w l lw 8 lc "dark-grey" ti "{/Symbol i} =         0", 'hrdty_m2_bif_e_0.5_k_8' u 1:($6*exp($1)) w l lw 8 lc "dark-grey" noti,\
    'hrdty_bif_e_0.5_k_8_i_1-1' u 1:($4*exp($1)) w l ls 2 ti "      = 1 (X_1)", 'hrdty_bif_e_0.5_k_8_i_1-1' u 1:($6*exp($1)) w l ls 1  ti "      = 1 (X_2)",\
    'hrdty_bif_e_0.5_k_8_i_1-2' i 0 u 1:($6*exp($1)) w l ls 2 noti, 'hrdty_bif_e_0.5_k_8_i_1-2' i 0 u 1:($4*exp($1)) w l ls 1 noti
    
### phase diagram in asymmetric case ###

reset
set tics scale 2

#set key left top

set xlabel "Dilution rate (@^{\261}{/Symbol f})"
set ylabel "Interval threshold ({/Symbol D}t_c^{sd})"
set xtics 1.
set xr [0:2.]

set yr [0:8]
set ytics 4

set bmargin 3.2


set output "hrdty_asym_c-delta-t_e_0.5_k_8.eps"
 
set style line 2  lc "#a5d5d8" lw 10
set style line 4  lc "#73a2c6" lw 10
set style line 6  lc "#4771b2" lw 10
 
p 'hrdty_m2_c-delta-t_phi-dt_e_0.5_k_8' w l lw 10 lc "grey" ti "{/Symbol i} = 0",\
    'hrdty_c-delta-t_e_0.5_k_8_i_1' w l ls 2  ti "    = 1",\
    'hrdty_c-delta-t_e_0.5_k_8_i_2' w l ls 4  ti "    = 2",\
    'hrdty_c-delta-t_e_0.5_k_8_i_4' w l ls 6  ti "    = 4"

set key invert
set output "hrdty_asym_c-dt_e_0.5_k_8_i_2.eps"
 p   'hrdty_asym_phi-cdt_step_e_0.5_k_8_i_2_g_0.1-2' w l  lw 8 lc 5 dt(2,2) ti "&{Step ({/Symbol t}}=0.1)",\
'hrdty_asym_phi-cdt_step_e_0.5_k_8_i_2_g_0.25' w l  lw 8 lc 4 dt(2,2) ti "&{Step ({/Symbol t}}=0.25)",\
'hrdty_asym_phi-cdt_step_e_0.5_k_8_i_2' w l  lw 8 lc 3 dt(2,2) ti "Step ({/Symbol t}=0.5)",\
'hrdty_asym_phi-cdt_gd_e_0.5_k_8_i_2_a_4-2' w l  lw 8 lc 2 ti "&{GD ({/Symbol a}}=4)",\
'hrdty_asym_phi-cdt_gd_e_0.5_k_8_i_2_a_2' w l  lw 8 lc 1 ti "GD ({/Symbol a}=2)",\
'hrdty_asym_phi-cdt_sd_e_0.5_k_8_i_2' w filledcurves above lc 'light-grey' noti, x < 0.1 ?  10 : 1/0 w filledcurves above  lc  'light-grey' noti,\
'hrdty_asym_phi-cdt_sd_e_0.5_k_8_i_2' w l lw 12 lc black ti "SD"

### bifurcation diagram for differencial reproduction with symmetric catalytic efficiency

reset
set tics scale 2

c = 5.29

set arrow 1 from c, 0 to c, 1  lc black lw 8 dt (2,2) nohead
set label 1 at c, -0.065  "{/Symbol D}t_c"

#unset key

set xlabel "Interval ({/Symbol D}t)"
set ylabel "Concentration (x)"
set xtics 3
set ytics 0.5
set xr [0:6]
set yr [0:1]
 
set output "hrdty_g-d_bif_e_0.5_k_8_a_2_g.eps"
p 'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0' u 1:($4) w l lw 12 lc 'grey' ti "X_1=X_2 ({/Symbol g} = 0)", 'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0' u 1:($6) w l lw 12 lc 'grey' noti, 'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0.5-1' u 1:($4) w l lw 12 lc 'red' ti "X_1 (X_1-dmnt)", 'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0.5-1' u 1:($6) w l lw 12 lc 'blue' ti "X_2 (X_1-dmnt)", 'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0.5-2' u 1:($6) w l lw 12 lc 'red' dt(2,2) ti "X_1 (X_2-dmnt)", 'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0.5-2' u 1:($4) w l lw 12 lc 'blue' dt(2,2) ti "X_2 (X_2-dmnt)"

### net dilution rate for differencial reproduction with symmetric catalytic efficiency

reset
set tics scale 2

c = 5.29

set arrow 1 from c, 0. to c, 1.25  lc black lw 12 dt (2,2) nohead front
#set label 1 at c, -0.065  "{/Symbol D}t_c"
set label 1 at c, -0.07  "{/Symbol D}t_c"
 
set xlabel "Interval ({/Symbol D}t)"
set ylabel "Reproduction rate ({/Symbol f})"
set xtics 5
set xr [0:10]
set ytics 1.
set yr [0.:2.0]

#set key  at  2.9, 1.2 #left top
#set key opaque
set key width 10 right top

set output "hrdty_g-d_phi_e_0.5_k_8_a_2_g.eps"
#p 'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0' ev 2::10 u 1:($2/$1) w l lw 12 lc 'grey' ti "{/Symbol g} = 0", 'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0.5-1' ev 2::10 u 1:($2/$1) w l lw 12 lc black ti "X_1-dmnt",  'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0.5-2' ev 2::10 u 1:($2/$1) w l lw 12 lc black dt(2,2) ti "X_2-dmnt"
p 1. w l lw 12 lc 'grey' ti "{/Symbol g} = 0&{.0}", \
'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0.5-1' u 1:($2/$1) w l lw 12 lc 1 ti "&{/Symbol g} = 0.5",  'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0.5-2' u 1:($2/$1) w l lw 12 lc 1 noti,\
'hrdty_g-d_bif_e_0.5_k_8_a_2_g_1.0-1' u 1:($2/$1) w l lw 12 lc 2 ti "&{/Symbol g} = 1.0",  'hrdty_g-d_bif_e_0.5_k_8_a_2_g_1.0-2' u 1:($2/$1) w l lw 12 lc 2 noti,\
'hrdty_g-d_bif_e_0.5_k_8_a_2_g_2.0-1' u 1:($2/$1) w l lw 12 lc 3 ti "&{/Symbol g} = 2.0", 'hrdty_g-d_bif_e_0.5_k_8_a_2_g_2.0-2'  u 1:($2/$1) w l lw 12 lc 3 noti

###
reset
set tics scale 2

#unset key

c = 3.715

set arrow 1 from c, 0 to c, 1  lc black lw 8 dt (2,2) nohead
set label 1 at c, -0.065  "{/Symbol D}t_c"

set xlabel "Interval ({/Symbol D}t)"
set ylabel "Concentration (x)"
set xtics 3
set ytics 0.5
set xr [0:6]
set yr [0:1]
 
set output "hrdty_asym_bif_e_0.5_k_8_g_0.5_i.eps"
p 'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0' u 1:($4) w l lw 8 lc 'grey' ti "X_1=X_2 ({/Symbol g} = 0)", 'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0' u 1:($6) w l lw 8 lc 'grey' noti, 'hrdty_asym_bif_e_0.5_k_8_g_0.5_i_1-1' u 1:($4) w l lw 8 lc 'red' ti "X_1 (X_1-dmnt)", 'hrdty_asym_bif_e_0.5_k_8_g_0.5_i_1-1' u 1:($6) w l lw 8 lc 'blue' ti "X_2 (X_1-dmnt)", 'hrdty_asym_bif_e_0.5_k_8_g_0.5_i_1-2' u 1:($4) w l lw 8 lc 'blue' dt(2,2) ti "X_1 (X_2-dmnt)", 'hrdty_asym_bif_e_0.5_k_8_g_0.5_i_1-2' u 1:($6) w l lw 8 lc 'red' dt(2,2) ti "X_2 (X_2-dmnt)"

###

reset
set tics scale 2

#c = 3.715
c = 4.07

set key left top

set arrow 1 from c, 0.53 to c, 0.58  lc black lw 8 dt (2,2) nohead
set label 1 at c, -0.065  "{/Symbol D}t_c"

set xlabel "Interval ({/Symbol D}t)"
set ylabel "Reproduction rate ({/Symbol f})"
set xtics 3
set xr [0:6]
set ytics 0.01
set yr [0.53:0.58]

set output "hrdty_asym_phi_e_0.5_k_8_g_0.5_i_1.eps"
#p  'hrdty_g-d_bif_e_0.5_k_8_a_2_g_0' ev 2::10 u 1:($2/$1) w l lw 12 lc 'grey' ti "{/Symbol g} = 0", 
p 'hrdty_asym_bif_e_0.5_k_8_g_0.5_i_1-1' ev ::10 u 1:($2/$1) w l lw 12 lc black ti "X_1-dmnt",  'hrdty_asym_bif_e_0.5_k_8_g_0.5_i_1-2' ev ::10 u 1:($2/$1) w l lw 12 lc black dt(2,2) ti "X_2-dmnt"




### for proof of the theorem
reset
set tics scale 2

a =  0.8605518
b = 0.8535529
c = 0.8464124

r = -20./(a-c + 0.01) * 0.8

set size ratio r

set yr [c - 0.005:a + 0.005]
 set xr [0:20] 
 set xtics ('0' 0, '{/Symbol t}' 10, '{/Symbol D}t' 20)
 set ytics ('{/Symbol c}*+{/Symbol h}_1' a, '{/Symbol c}*' b, '{/Symbol c}*-{/Symbol h}_2' c)
 
 set arrow 1 from 10, c - 0.005 to 10, a + 0.005 dt (2,2) lw 6 lc black nohead
 

set output 'hrdty-proof-2.eps'
 p 'hrdty_m2-step_ts_e_0.5_k_8_dt_20' u ($1-80):($4+$6) w l lw 12 lc black noti , 'hrdty_m2_ts_e_0.5_k_8_dt_20' u ($1-80):($4+$6) w l lw 12 dt (5,5) lc black noti, a lc black lw 6 dt(2,2) noti, c lc black lw 6 dt(2,2) noti
 
set size 1.2,1.
set size ratio -20
  set arrow 1 from 10, 0.1 to 10, 0.9 dt (2,2) lw 6 lc black nohead
 set output 'hrdty-proof-1.eps'
 set yr [0.1:0.9]
 set ytics ('@^{\261}{/Symbol f}-{/Symbol x}/({/Symbol D}t-{/Symbol t})' 0.25, '@^{\261}{/Symbol f}' 0.5, '@^{\261}{/Symbol f}+{/Symbol x}/{/Symbol t}' 0.75)
 p 0.5 w l lw 12 dt (5,5) lc black noti, x > 10 ? 0.25 : 1/0 w l lw 12 lc black noti, x < 10 ? 0.75 : 1/0 w l lw 12 lc black noti

set size 1.15,1.
set size ratio -0.727272
  set arrow 1 from 0.8, -0.1 to 0.8, 1. dt (2,2) lw 6 lc black nohead
 set output 'hrdty-proof-3.eps'
 set yr [-0.1:1.]
 set xr [0:1]
  set xtics ('0' 0, '{/Symbol t}' 0.8, '{/Symbol D}t' 1)
 set ytics ('0' 0., '@^{\261}{/Symbol f}' 0.25, '@^{\261}{/Symbol f}{/Symbol D}t/({/Symbol D}t-{/Symbol t})' 0.75)
# p 0.25 w l lw 12 dt (5,5) lc black noti, x < 0.8 ? 0 : 1/0 w l lw 12 lc black noti, x > 0.8 ? 0.75 : 1/0 w l lw 12 lc black noti
 p 0.25 w l lw 6 dt (2,2) lc black noti, 0. w l lw 12 dt (5,5) lc black noti, x < 0.8 ? 0 : 1/0 w l lw 12 lc black noti, x > 0.8 ? 0.75 : 1/0 w l lw 12 lc black noti


a = 0.5051993
b = 0.992186
c = 0.3662991
d = 0.992771

# set size 1.,1.
set size ratio -1.
  set arrow 1 from 0.8, 0.3 to 0.8, 1.1 dt (2,2) lw 6 lc black nohead
set output 'hrdty-proof-4.eps'
 set xr [0:1]
 set yr [0.3:1.1]
set xtics ('0' 0, '{/Symbol t}' 0.8, '{/Symbol D}t' 1)
set ytics ('{/Symbol c}^{sd}(0)' c, '{/Symbol c}(0)' a, '{/Symbol c}({/Symbol t})' b)

p 'hrdty_m2-step_e_0.5_k_8_dt_1' u ($1-90.2):($4+$6) w l lw 12 lc black noti, 'hrdty_m2_e_0.5_k_8_dt_1' u ($1-90.001):($4+$6) w l lw 12 dt (5,5) lc black noti, a lc black lw 6 dt(2,2) noti, b lc black lw 6 dt(2,2) noti, c lc black lw 6 dt(2,2) noti

