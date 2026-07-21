//two competing ACR models by adaptive Runge-Kutta

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>

using namespace std;

typedef unsigned long long ULL;


int seed;

double h;
double init_h;

double maxtime;
double interval;

double delta_t;

double alpha, const_rev, gamma_const, iota_const;

double k_const;
double f_const;
double epsilon;
double phi;

double volume = 50.;

double x2_0 = 0.01;

int sim_type_flag;
int model_type_flag;
int dilution_type_flag;

double param_srt,param_end,param_inc;
int dim = 5;

int nsteps = 2;


inline void func (double, const double*, double*);


//do not change h value adaptively (h could be larger than the delta t..)
inline int ark (double *x, double *t, double *h, double *k1, double *k2, double *k3, double *k4, double *k5, double *k6, double *k7, double *yk0, double *yk1, double *yk2, double *yk3, double *yk4, double *yk5, double *yk6, double *err) {
    double hmin = 1e-8,hmax = 1e-4;
    double eps = 1e-8;

    const double a2 = 1.0L / 5, b21 = 1.0L / 5;
    const double a3 = 3.0L /10, b31 = 3.0L / 40, b32 = 9.0L / 40;
    const double a4 = 4.0L / 5, b41 = 44.0L / 45,b42 = -56.0L/ 15,b43 = 32.0L / 9;
    const double a5 = 8.0L / 9, b51 = 19372.0L / 6561, b52 = -25360.0L / 2187, b53 = 64448.0L / 6561, b54 = -212.0L / 729;
    const double a6 = 1.0L, b61 = 9017.0L / 3168, b62 = -355.0L / 33, b63 = 46732.0L / 5247, b64 = 49.0L / 176, b65 = -5103.0L / 18656;
    const double a7 = 1.0L, b71 = 35.0L / 384, b73 = 500.0L / 1113, b74 = 125.0L / 192, b75 = -2187.0L / 6784, b76 = 11.0L / 84;
    double c1 = 35.0L / 384, c3 = 500.0L / 1113, c4 = 125.0L / 192, c5 = -2187.0L / 6784, c6 = 11.0L / 84;
    double e1 = 71.0L / 57600, e3 = -71.0L /  16695, e4 = 71.0L/1920, e5 = -17253.0L / 339200, e6 = 22.0L/ 525, e7 = -1.0L/40;
    double tk0 ,tk1 ,tk2 ,tk3 ,tk4 ,tk5 ,tk6;

    tk0 = *t;
    for (int i = 0; i < dim; ++i)
        yk0[i] = x[i];
    func(tk0, yk0, k1);
    for (int i = 0; i < dim; ++i)
        k1[i] *= *h;
    tk1 = *t + a2 * *h;
    for (int i = 0; i < dim; ++i)
        yk1[i] = x[i] + b21*k1[i];
    func(tk1, yk1, k2);
    for(int i = 0; i < dim; ++i)
        k2[i] *= *h;
    tk2 = *t + a3 * *h;
    for (int i = 0; i < dim; ++i)
        yk2[i] = x[i] + b31*k1[i] + b32*k2[i];
    func(tk2, yk2, k3);
    for (int i = 0;i<dim;i++)
        k3[i] *= *h;
    tk3 = *t + a4 * *h;
    for (int i = 0; i < dim; ++i)
        yk3[i] = x[i] + b41*k1[i] + b42*k2[i] + b43*k3[i];
    func(tk3, yk3, k4);
    for (int i = 0; i < dim; ++i)
        k4[i] *= *h;
    tk4 = *t + a5 * *h;
    for (int i = 0; i < dim; ++i)
        yk4[i] = x[i] + b51*k1[i] + b52*k2[i] + b53*k3[i] + b54*k4[i];
    func(tk4, yk4, k5);
    for (int i = 0; i < dim; ++i)
        k5[i] *= *h;
    tk5= *t + a6 * *h;
    for (int i = 0; i < dim; ++i)
        yk5[i] = x[i] + b61*k1[i] + b62*k2[i] + b63*k3[i] + b64*k4[i] + b65*k5[i];
    func(tk5, yk5, k6);
    for (int i = 0; i < dim; ++i)
        k6[i] *= *h;
    tk6 = *t + a7 * *h;
    for(int i = 0; i < dim; ++i)
        yk6[i] = x[i] + b71*k1[i] + b73*k3[i] + b74*k4[i] + b75*k5[i] + b76*k6[i];

    func(tk6, yk6, k7);
    for (int i = 0; i < dim; ++i)
        k7[i] *= *h;
    *t = *t + *h;

    for (int i = 0; i < dim; ++i)
        x[i] = x[i] + c1*k1[i] + c3*k3[i] + c4*k4[i] + c5*k5[i] + c6*k6[i];
    
    double s;
    
    for(int i=0;i<dim;i++)
        err[i]= e1*k1[i] + e3*k3[i] + e4*k4[i] + e5*k5[i] + e6*k6[i] + e7*k7[i];
    double erra=0.0L;
    for(int i=0;i<dim;i++)
        erra += (err[i])*(err[i]);
    erra=sqrtl(erra);
    
    if(erra > 0.0L){
        s=powl(eps * (*h)/(2.0L*(erra)),0.2L);
    }else{
        s=4.0L;
    }
    if(s<0.25L){
        s=0.25L;
    }else if(s>4.0L){
        s=4.0L;
    }

    *h = s * (*h);
    if(*h < hmin){
        *h =hmin;
    }else if(*h > hmax){
        *h =hmax;
    }

    return 0;
}


inline void func(double t, const double *x, double *xdash) {
    for (int i = 0; i < dim; ++i) {
        xdash[i] = 0;
    }
    
//    //non monotonic growth rate
//    if (is_model == 2) {
//        double s = f_const / phi - x[2] - x[4];
//
//        double a = 0.2;
//        double b = 0.5;
//
//        xdash[2] = s * (epsilon + k_const * x[2] *x[2]* (x[2]*x[2] - 3./2.*(a+b)*x[2]+3.*a*b));
//        xdash[4] = s * (epsilon + k_const * x[4] *x[4]* (x[4]*x[4] - 3./2.*(a+b)*x[4]+3.*a*b));
//    }
    
    
    if (model_type_flag == 0) {
        //main model with reversible reaction (1st order)
        double s = f_const / phi - x[2] - x[4];
        
        xdash[2] = (s - const_rev*x[2]) * (epsilon + (k_const+iota_const*.5)*x[2]);
        xdash[4] = (s - const_rev*x[4]) * (epsilon + (k_const-iota_const*.5)*x[4]);
    }
    
    if (model_type_flag == 1) {
        //main model with reversible reaction (2nd order)
        double s = f_const / phi - x[2] - x[4];
        
        xdash[2] = (s - const_rev*x[2]) * (epsilon + (k_const+iota_const*.5)*x[2]*x[2]);
        xdash[4] = (s - const_rev*x[4]) * (epsilon + (k_const-iota_const*.5)*x[4]*x[4]);
    }
    
    if (model_type_flag == 2) {
        // two step reaction model with reversible
        double s = f_const / phi;
        for (int i = 1;i < dim; ++i) {
            s -= x[i];
        }
        
        xdash[1] = s * (epsilon + k_const*x[2]) - (x[1]*(1+const_rev) - const_rev*x[2]) * (epsilon + k_const*x[2]);
        xdash[2] = (x[1] - const_rev*x[2]) * (epsilon + k_const*x[2]);
        xdash[3] = s * (epsilon + k_const*x[4]) - (x[3]*(1+const_rev) - const_rev*x[4]) * (epsilon + k_const*x[4]);
        xdash[4] = (x[3] - const_rev*x[4]) * (epsilon + k_const*x[4]);
     }
    
    if (model_type_flag == 3) {
        double s_0 = f_const / phi * .2  - x[2] - x[4];
        double s_1 = f_const / phi * (5.+iota_const) - x[1] - x[2];
        double s_2 = f_const / phi * (5.-iota_const) - x[4];
        
        xdash[1] = (alpha * s_1 - s_0 * x[1]) * (epsilon + k_const*x[2]);
        xdash[2] = s_0 * x[1] * (epsilon + k_const*x[2]);
        xdash[4] = s_0 * s_2 * (epsilon + k_const*x[4]);
    }
    
//    if (model_type_flag == 3) {
//        // Azoarcus with N reaction steps
//        double s = f_const / phi;
//        for (int i = 1;i < dim; ++i) {
//            s -= x[i];
//        }
//
//        for (int i = 0; i < dim; ++i) {
//            xdash[i] = 0;
//        }
//        xdash[1] = (epsilon + k_const*x[nsteps]) * s;
//        xdash[nsteps+1] = (epsilon + k_const*x[2*nsteps]) * s;
//
//        for (int i = 1; i < nsteps; ++i) {
//            xdash[i] -= (epsilon + k_const*x[nsteps]) * x[i];
//            xdash[i+1] += (epsilon + k_const*x[nsteps]) * x[i];
//
//            xdash[nsteps+i] -= (epsilon + k_const*x[2*nsteps]) * x[nsteps+i];
//            xdash[nsteps+i+1] += (epsilon + k_const*x[2*nsteps]) * x[nsteps+i];
//        }
//    }
    
    if (model_type_flag == 4) {
        // Azoarcus with reversible reaction
        double s = f_const / phi - x[2] - x[4];
//        for (int i = 1;i < dim; ++i) {
//            s -= x[i];
//        }
        double a = 1.;//*f_const / phi;// - x[1] - x[2];
        double b = 1.;//*f_const / phi;// - x[3] - x[4];
        
        xdash[1] = (a - const_rev*x[1] - s*x[1] + const_rev*x[2]) * (epsilon + (k_const+iota_const*.5)*x[2]);
        xdash[2] = (s*x[1] - const_rev*x[2]) * (epsilon + (k_const+iota_const*.5)*x[2]);
        xdash[3] = (b - const_rev*x[3] - s*x[3] + const_rev*x[4]) * (epsilon + (k_const-iota_const*.5)*x[4]);
        xdash[4] = (s*x[3] - const_rev*x[4]) * (epsilon + (k_const-iota_const*.5)*x[4]);
    }

    //dilution by growth and division
    if (dilution_type_flag == 2 || dilution_type_flag == 3) {

        double tmp = (exp( f_const*(1-alpha)*delta_t) - 1.) / (1.-alpha) / (t * (exp( f_const*(1-alpha)*delta_t ) - 1.)  + delta_t);
        
        if (dilution_type_flag == 2)
            tmp -= gamma_const * (x[2]-x[4]);
        if (dilution_type_flag == 3)
            tmp -= gamma_const * (x[2]+x[4]);

        for (int i = 1; i < dim; ++i) {
            xdash[i] -= x[i] * tmp;
        }
        
        xdash[0] = tmp; // x[0] is the cumulative dilution rate.
    }
    
//
//    if (dilution_type_flag == 4) {
//        alpha = 2 * phi;
//        double tmp = t < 0.5 * delta_t ? phi - alpha *0.5 : phi + alpha *0.5;
//
//        for (int i = 1; i < dim; ++i) {
//            xdash[i] -= x[i] * tmp;
//        }
//    }
    
    if (dilution_type_flag == 4) {
        alpha = 1./gamma_const * phi;
        double tmp = t < (1.-gamma_const) * delta_t ? 0. : alpha;
        
        for (int i = 1; i < dim; ++i) {
            xdash[i] -= x[i] * tmp;
        }
    }

    return;
}

double time_course (double *x, double **cmp) {
    double time;
    double prev_time = 0., prev_time2 = 0.;
    double sum = 0.;
    int n = 0;
    const int ncycle = (int)(maxtime / delta_t);
    double total_time = 0;
    
    double init_delta_t = delta_t;
    
//    mt19937 engine(seed);
    
    const double eps = 1e-8;
    double *k1, *k2, *k3, *k4, *k5, *k6, *k7;
    k1 = new double[dim]; k2 = new double[dim]; k3 = new double[dim]; k4 = new double[dim]; k5 = new double[dim]; k6 = new double[dim]; k7 = new double[dim];
    double *yk0, *yk1, *yk2, *yk3, *yk4, *yk5, *yk6;
    yk0 = new double[dim]; yk1 = new double[dim]; yk2 = new double[dim]; yk3 = new double[dim]; yk4 = new double[dim]; yk5 = new double[dim]; yk6 = new double[dim];

    double *err;
    err = new double[dim];

    if (sim_type_flag == 0) {
        cout << "#time" ;
        for(int i = 0; i < dim; ++i)
            cout <<  ' ' << "x_i";
        cout << ' ' << "h" << endl;
    }
    
    double prev_x[dim];
    for(int i=0; i < dim; ++i)
        prev_x[i]=0;
    for (n = 0; n < ncycle; ++n) {
        
        for(int i=0; i < dim; ++i)
            prev_x[i] = x[i];
        
        x[0] = 0.;
        
//        if (sim_type_flag == 0) {
//            cout << total_time ;
//            for(int i = 0; i < dim; ++i)
//                cout <<  ' ' << x[i];
//            cout << ' ' << h << endl;
//        }
       
        for (time = 0; time < delta_t; ) {
            
            ark(x,&time, &h, k1, k2, k3, k4, k5, k6, k7, yk0, yk1, yk2, yk3, yk4, yk5, yk6, err);

            
            if (sim_type_flag == 0 && (total_time + time - prev_time2 >= interval)) { //printing time course
                prev_time2 = total_time + time;
                cout << total_time + time ;
                for(int i = 0; i < dim; ++i)
                    cout <<  ' ' << x[i];
                cout << ' ' << h << endl;
            }
            
        }
        
        total_time += delta_t;
        
        if (sim_type_flag == 0) { //printing time course
             cout << endl;
        }
       
        //double m = exp(phi*delta_t);
        double m = exp(phi*init_delta_t);
       
        if (dilution_type_flag == 1) {
            
//            if(x[2] > x[4]) {
//                for(int i = 1; i < dim; ++i)
//                    x[i] /= exp((phi+0.1)*init_delta_t);
//            } else {
//                for(int i = 1; i < dim; ++i)
//                    x[i] /= exp((phi-0.1)*init_delta_t);
//            }
////

            for(int i = 1; i < dim; ++i) {
                
                x[0] = 0.;
                x[i] /= m;

                
            }
        }
        
        h = init_h;


        if(sim_type_flag == 2) { //fixation for drawing nullclines
            x[4] = x2_0 / m;
        }
    }
    
    return maxtime;
    
}



void bifurcation_diagrams (double *x) { //drawing the bifurcation diagram of the delta t
 
    
//    for (double dt2 = 0.05; dt2 < 10.; dt2 += 0.05) {
//        delta_t= dt2;
//
        for (int i = 0; i < dim; ++i)
            x[i] = 0.;
    x[2] = f_const/phi/2./1.;
    
    for (double dt = param_srt; dt < param_end; dt += param_inc) {
    //    for (double dt = param_srt; dt > param_end; dt -= param_inc) {

        //phi = dt;
        //delta_t = dt;
        //epsilon = dt;
        //f_const = phi;
        iota_const = dt;
        
//        x[2] = f_const/phi/2.;
        //x[4] = f_const/phi/2.;

        time_course(x, NULL);
        
        //x[0];
        
        //cout << delta_t;
        cout << dt;
//        //cout << epsilon;
    //    cout << dt2 << ' ' << dt;
        //cout << phi;
        for(int i = 0; i < dim; ++i)
            cout << ' ' << x[i];
        
    //    cout <<' ' << - 4*epsilon / (x[2]+x[4])/ (x[2]+x[4]) + k_const;

        cout << ' ' << h << endl;
        
    }
//
//    cout << endl ;
//    }
    
    return ;
}

void nullclines (double *x) { //drawing nullclines ( check dilution procedure in timecourse() )
    //for (x2_0 = f_const / phi * 0.001; x2_0 < f_const / phi; x2_0 *= pow(1000., 1./100.)) {
    double m = exp(phi*delta_t);
    
    for(int i = 0; i < dim; ++i)
        x[i] = 0;
    
    x[nsteps] =f_const / phi - x2_0 / m;
    x[2*nsteps] = x2_0 / m;
    
    for (x2_0 =param_srt; x2_0 < param_end; x2_0 += param_inc) {
        
        time_course(x, NULL);
        
        cout << x2_0;
        for(int i = 0; i < dim; ++i)
            cout << ' ' << x[i];// * exp ( delta_t * phi);
        cout << endl;
    }
//    cout << endl << endl;
//
//    for(int i = 0; i < dim; i++)
//        x[i] = 0;
//
//    x[nsteps] = x2_0 / m;
//
//    for (x2_0 = param_end; x2_0 > param_srt; x2_0 -= param_inc) {
//
//
//        time_course(x, NULL);
//
//        cout << x2_0;
//        for(int i = 0; i < dim; ++i)
//            cout << ' ' << x[i];
//        cout << endl;
//    }
}

//derive upper threshold critical delta t
void critical_delta_t (double *x) { //drawing dependence of critical delta t on the parameters.

    for (double a = param_srt; a < param_end; a += param_inc) {
        
        //k_const = a;
        //epsilon = a;
        
        gamma_const = a;
        
        //phi = a;
        f_const = phi; // don't forget when sweep phi...

       // double min = 0.005, max = 10.1;
        double min = 3., max = 6.;
        //the point where x1-dominant state disappear (should be k2 > k1)
        for (int i = 0; i < 100; ++i) {
            double c = (min + max)/2.;
            delta_t = c;
            
            for(int i= 0 ; i < dim; ++i)
                x[i] = 0.;
            
            double m = exp(phi*delta_t);

            x[nsteps] = f_const / phi;
            
            time_course(x, NULL);
            
            if ((x[nsteps] - x[2*nsteps])  < 1e-6)
                max = c;
            else
                min = c;
            
            if (max - min < 1e-6) {
                cout << a << ' ' << delta_t  << endl;
                break;
            }
        }
        
    }
}

//derive upper threshold for degradation rate phi
void critical_phi (double *x) { //drawing dependence of critical delta t on the parameters.
        
    for (delta_t = param_srt; delta_t < param_end; delta_t += param_inc) {

        double min = 0.005, max = 2.;

        //the point where x1-dominant state disappear (should be k2 > k1)
        for (int i = 0; i < 100; ++i) {
            double c = (min + max)/2.;
            f_const = c;
            phi = c;

            for(int i= 0 ; i < dim; ++i)
                x[i] = 0.;

            double m = exp(phi*delta_t);

            x[nsteps] = f_const / phi;

            time_course(x, NULL);

            if ((x[nsteps] - x[2*nsteps])  <  1e-6)

                max = c;
            else
                min = c;

            if (max - min < 1e-6) {

                cout << phi << ' ' <<  delta_t << endl;
                break;
            }
        }

    }
}
//
////derive lower threshold for degradation rate phi
//void critical_phi_low (double *x) { //drawing dependence of critical delta t on the parameters.
//
//    for (delta_t = param_srt; delta_t < param_end; delta_t += param_inc) {
//
//        double min = 0.01, max = 0.11;
//
//        const double precision = 0.001;
//
//        for(int i= 0 ; i < dim; ++i)
//            x[i] = 0.;
//
//        x[nsteps] = f_const / phi;
//
//        for (double c = max; c > min; c -= precision) {
//            f_const = c;
//            phi = c;
//
//            double m = exp(phi*delta_t);
//
//
//            time_course(x, NULL);
//
//            //cout << c << ' ' << x[nsteps] << ' ' <<  x[2*nsteps] << endl;
//
//            if ((x[nsteps] - x[2*nsteps])  < 1e-4) {
//
//                    cout << phi + precision/2. << ' ' <<  delta_t << endl;
//                    break;
//            }
//        }
//
//    }
//}


int main (int argc, char *argv[]) {
    double started_time = clock();
    
    cout << "# rnd_seed h maxtime interval delta_t eps kappa alpha const_rev gamma_const iota_const sigma=phi model_type dil_type sim_type (psrt pend pinc)" << endl;
    cout << "#";
    for (int i = 1; i < argc; ++i) {
        cout << ' ' << argv[i];
    }
    cout << endl;

    int i = 1;
    //input of parameters
    seed = atoi(argv[i++]);
    
    h  = atof(argv[i++]);
    
    init_h = h; // at beginning of each cycle, h is initialized by this
    
    maxtime = atof(argv[i++]);
    interval = atof(argv[i++]);

    delta_t = atof(argv[i++]);
    
    epsilon = atof(argv[i++]);
    k_const = atof(argv[i++]);

    alpha = atof(argv[i++]);
    const_rev = atof(argv[i++]);
    gamma_const = atof(argv[i++]);
    
    iota_const = atof(argv[i++]);
    
    f_const = atof(argv[i++]);
    phi = f_const;
    
    model_type_flag = atoi(argv[i++]); //0 -> one-step with 1st order, 1 -> one-step, 2 -> two-step, 4 -> Azoarcus model
    dilution_type_flag = atoi(argv[i++]); //1 -> serial dilution, 2 -> growth-division
  
    sim_type_flag = atoi(argv[i++]); // 0 -> time series, 1 -> bifurcation diagram, 2 -> nullclines, 3 -> critical delta t, 5 -> transition time (stochastic)
    
    if (sim_type_flag >= 1) {
        param_srt = atof(argv[i++]);
        param_end = atof(argv[i++]);
        param_inc = atof(argv[i++]);
    }
    
    volume = param_srt;
    
    //initialization

    double *x, *avgx;
    x = new double[dim];
    for(int i = 0; i < dim; ++i)
        x[i] = 0.;
    
    if (sim_type_flag == 0) { // time course
        double m = exp(phi*delta_t);
        x[2] = f_const/phi  * 0.2 ;
        
        time_course(x, NULL);
    }
    if (sim_type_flag == 1) {
        bifurcation_diagrams(x);
    }
    if (sim_type_flag == 2) {
        nullclines(x);
    }
    if (sim_type_flag == 3) {
        critical_delta_t(x);
        //critical_phi(x);
        //critical_phi_low(x);
    }

    cout << '#' << (clock() -started_time)/CLOCKS_PER_SEC << endl;
}


