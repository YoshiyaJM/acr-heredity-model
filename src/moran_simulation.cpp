//Moran-like simulation of growth-division of competing acs model

#include <iostream>
#include <iomanip>
#include <string>
#include <sstream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <cfloat>
#include <random>
#include <ctime>
#include <random>

using namespace std;
typedef unsigned long long ULL;

double epsilon;
double const_k;
double const_f;
double const_iota;

double phi;
int seed;

int ncells;

const int nreact=2;

double volume;

double *cell_volumes;
double *cell_propensities;
double *cell_divisiontime;

double init_delta_t;
double interval_time = 0.01;
int nsteps;

int sim_type_flag;

std::uniform_real_distribution<> disReal(0.0, 1.0); // Range: [0.0, 1.0)
std::random_device rd;  // Seed generator
std::mt19937 gen(rd()); // Linear congruential engine seeded with random_device

inline double urd(){
    return disReal(gen);
}

double gauss(){
    static int sw = 0;
    static double t,uu;
    
    if(sw == 0){
        sw = 1;
        t = sqrt(-2 * log(1 - urd()));
        uu = 2 * M_PI * urd();
        return t * cos(uu);
    }else{
        sw = 0;
        return t * sin(uu);
    }
}

void calc_propencity (int idxc, int *x) {
    double sum = 0.;
    
    int s = (int)cell_volumes[idxc] - x[nreact*idxc+0] - x[nreact*idxc+1];
    if (s < 0)
        s = 0;

    sum += (double)s * (epsilon + (const_k+const_iota*.5) * x[nreact*idxc+0]/cell_volumes[idxc] * (x[nreact*idxc+0]-1)/cell_volumes[idxc]);
    sum += (double)s * (epsilon + (const_k-const_iota*.5) * x[nreact*idxc+1]/cell_volumes[idxc] * (x[nreact*idxc+1]-1)/cell_volumes[idxc]);

    cell_propensities[idxc] = sum;
    
}

//one step in the Gillespie algorithm
void step (double &t, int *x, double delta_t, int idxc) {

    double prob_0=0,prob[2];
    
    int s = (int)cell_volumes[idxc] - x[nreact*idxc+0] - x[nreact*idxc+1];

    if (s <= 0) {
        t = DBL_MAX;
        return;
    }
    
    //quadratic reproduction rates
    prob[0] = (double)s * (epsilon + (const_k+const_iota*.5) * x[nreact*idxc+0]/cell_volumes[idxc] * (x[nreact*idxc+0]-1)/cell_volumes[idxc]);
    prob[1] = (double)s * (epsilon + (const_k-const_iota*.5) * x[nreact*idxc+1]/cell_volumes[idxc] * (x[nreact*idxc+1]-1)/cell_volumes[idxc]);
    
//     //first order
//        prob[0] = (double)s * (epsilon+  (const_k+const_iota*.5)* x[nreact*idxc+0]/volume);
//        prob[1] = (double)s * (epsilon+  (const_k-const_iota*.5)* x[nreact*idxc+1]/volume);
//
//
    for (int i=0; i<2; i++)
        prob_0 += prob[i];
    
    int i=0;
    double cmp = prob[0], rnd = prob_0*urd();
   // cout << cmp<<  ' ' << urd() << endl;

    while (cmp<rnd) {
        i++;
        cmp+=prob[i];
    }
    
    //cout << i << endl;
    //cout << prob[1]<<  ' ' << prob[0] << endl;
    
//    t+=-log(urd())/prob_0;

//    if (t > delta_t)
//        return;
    
    if(s>0){
        x[nreact*idxc+i]++;
//        x[0]--;
    }
    
    calc_propencity(idxc, x);
    
}

double selection_pressure(double t, double x, double gamma) {
    double tmp = 0;
    
    if (t >= 100 && t < 200) {
        if (x > 0)
            tmp = gamma;
        else if (x < 0)
            tmp = -gamma;
            
    }
    else if (t >= 200) {
        if (x < 0)
            tmp = gamma;
        else if (x > 0)
            tmp = -gamma;
    }
    
    return tmp;
}


double timeseries(){
    
    mt19937 engine(seed);
    
    //double delta_t = - init_delta_t * log(urd());
    double delta_t = init_delta_t;
    double total_time = 0;
    
    int dim = nreact * ncells;
    int x[dim];
    
    double total_dilution = 1;
    
    for (int i=0; i<dim; i++)
        x[i] = 0;
    
    for (int i = 0; i < ncells; ++i) {
        cell_volumes[i] = volume + urd() * volume;
        cell_divisiontime[i] = 0.;
    }
    
    std::binomial_distribution<> distribution(volume*.5, exp(-phi * init_delta_t));
    for (int i = 0; i < ncells; ++i) {
        x[i*nreact+0] = distribution(engine);
        x[i*nreact+1] = distribution(engine);
    }
    
    for (int i = 0; i < ncells; ++i) {
        calc_propencity(i, x);
    }
    
    //x[1] =  (double)volume / exp(const_f * delta_t);
    
//    x[0] = volume - x[1] - x[2];
    
    double max_time = nsteps * delta_t;
    
    double prev_t = 0.;
    
    double time_inc;
    
    
    double time = 0;
    while (time < max_time) {
        double sum = 0;
        for (int i = 0; i < ncells; ++i) {
            sum += cell_propensities[i];
        }
        
        int idxc=0;
        double cmp = cell_propensities[0], rnd = sum*urd();

        while (cmp<rnd) {
            idxc++;
            cmp+=cell_propensities[idxc];
        }
        
        step(time, x, delta_t, idxc);

        time_inc = -log(urd())/sum;
        time += time_inc;
        
        double growth_rate = 1.;
        double gamma = 0.05;
        for (int i = 0; i < ncells; ++i) {
            double tmp = 0.;
            
            tmp = selection_pressure(time, (x[i*nreact+0] - x[i*nreact+1])/cell_volumes[i], gamma);
            /*
            if (time >= 100 && time < 200)
                tmp = (x[i*nreact+0] - x[i*nreact+1])/cell_volumes[i] * gamma;
            else if (time >= 200)
                tmp = (x[i*nreact+1] - x[i*nreact+0])/cell_volumes[i] * gamma;
            */
            if (tmp < -1)
                tmp = -1 + 1e-4;
             
                
            cell_volumes[i] += cell_volumes[i] * (growth_rate + tmp) * time_inc;
            
            
        }
        
        //if volume exceeds threshold divide into two
        for (int i = 0; i < ncells; ++i) {
            if (cell_volumes[i] >= 2 * volume) {
                
                int cnt0 = 0, cnt1 = 0, cnt2 = 0;
                for (int i = 0; i < ncells; ++i) {
//                    if (x[i*nreact+0] >= 2. * x[i*nreact+1])
//                        cnt0++;
//                    else if (x[i*nreact+1] >= 2. * x[i*nreact+0])
//                        cnt1++;
//                    else
//                        cnt2++;
                    
                        if ( (x[i*nreact+0] - x[i*nreact+1])/cell_volumes[i] >= 0.5 )
                            cnt0++;
                        else if ( (x[i*nreact+1] - x[i*nreact+0])/cell_volumes[i] >= 0.5 )
                            cnt1++;
                        else
                            cnt2++;
                }
                
                cout << time << ' ' << cnt0 << ' ' << cnt1 << ' ' << cnt2;
                cout << ' ' << cell_volumes[i] << ' ' << cell_propensities[i] << ' ' << time - cell_divisiontime[i] << ' ' << x[i*nreact+0] << ' ' << x[i*nreact+1];
                
                cout << endl;
                
                int idxr = urd() * ncells;
                while (i == idxr) {
                    idxr = urd() * ncells;
                }
                
                int tmp;
                for (int k = 0; k < nreact; ++k) {
                    binomial_distribution<> distribution(x[i*nreact+k], 1./2);
                    tmp = distribution(engine);
                    x[idxr*nreact+k] = tmp;
                    x[i*nreact+k] -= tmp;
                }
                
                cell_volumes[i] = volume;
                cell_volumes[idxr] = volume;
                
                calc_propencity(i, x);
                calc_propencity(idxr, x);
                
                cell_divisiontime[i] = time;
                cell_divisiontime[idxr] = time;
                
            }
        }
        
        if (time - prev_t > interval_time) {
            
            prev_t = time;
        
//            int cnt0 = 0, cnt1 = 0, cnt2 = 0;
//            for (int i = 0; i < ncells; ++i) {
//                if (x[i*nreact+0] >= 2. * x[i*nreact+1])
//                    cnt0++;
//                if (x[i*nreact+1] >= 2. * x[i*nreact+0])
//                    cnt1++;
//                else
//                    cnt2++;
//            }
            
//            cout << time << ' ' << cnt0 << ' ' << cnt1 << ' ' << cnt2;
//            for (int i = 0; i < ncells; ++i) {
//                cout << ' ' << cell_volumes[i] << ' ' << cell_propensities[i] << ' ' << x[i*nreact+0] << ' ' << x[i*nreact+1];
//            }
//            cout << endl;
            
        }

    }


//    for (int s=0; s<nsteps; s++) {
////        x[0] += const_f * volume;
////        double prev_t = 0.;
//
//       // cout << s << ' ' << x[0] << ' ' << x[2] << endl;
//
//        for (int idxc=0; idxc < ncells; ++idxc) {
//            double time = 0;
//            while (time < delta_t) {
//                step(time, x, delta_t, idxc);
//
////                if(sim_type_flag == 1) {
////                    if ( x[1] <= x[2] && time < delta_t )
////                        return total_time + time;
////                }
//
//
////                if (sim_type_flag == 0 && time - prev_t > interval_time) {
////                    prev_t = time;
////                    if (time > delta_t)
////                        cout << total_time + delta_t <<  ' ' << x[0] <<' ' << x[1] << ' ' << x[2] << endl;
////                    else
////                        cout << total_time + time <<  ' ' << x[0] <<' ' << x[1] << ' ' << x[2] << ' ' << total_dilution << endl;
////                }
//
//            }
//        }
//
//        double growth_rate = 0.01;
//        for (int idxc=0; idxc < ncells; ++idxc) {
//            cell_volumes[idxc] += cell_volumes * growth_rate * time_inc;
//        }
//
//
//
//       // cout << s <<  ' ' << x[0] <<' ' << x[1] << ' ' << x[2] << endl;
//
//        int cnt = 0;
//        for (int i=0; i<ncells; ++i) {
//            if (x[i*nreact+0] > x[i*nreact+1])
//                cnt++;
//        }
//        cout << s << ' ' << cnt << endl;
////
////        cout << '#' << s << endl;
////        for (int i=0; i<ncells; i++) {
////            cout << x[i*nreact] << ' ' << x[i*nreact+1] << endl;
////        }
////        cout << endl << endl;
//
////        int nprime=0;
////
////        int mm = (int)exp(phi * init_delta_t) + 1;
////
//////        cout << m << endl;
////
////        int m;
////
////        int xprime[(mm+1)*ncells*nreact];
////
////        for (int i=0; i<ncells; ++i) {
//////            if (x[i*nreact+0] > x[i*nreact+1])
////            if (s < 100 || (s>=100 && s < 200 && x[i*nreact+0] > x[i*nreact+1]) || (s>=200 && x[i*nreact+0] < x[i*nreact+1]))
////                m = mm;
////            else
////                m = mm+1;
////
////            for (int j=0; j<m-1; ++j) {
////                for (int k=0; k<2; ++k) {
////                    binomial_distribution<> distribution(x[i*nreact+k], 1./(m-j));
////                    xprime[nreact*nprime+k] = distribution(engine);
////                    x[i*nreact+k] -= xprime[nreact*nprime+k];
////                }
////                nprime++;
////            }
////            for (int k=0; k<2; ++k) {
////                xprime[nreact*nprime+k] = x[i*nreact+k];
////            }
////            nprime++;
////        }
////
//////        cout << '#' << s << endl;
//////        for (int i=0; i<nprime; i++) {
//////            cout << xprime[i*nreact] << ' ' << xprime[i*nreact+1] << endl;
//////        }
//////        cout << endl << endl;
////
////
////        for (int i=0; i < ncells; ++i) {
////            int r = urd() * nprime;
////            for (int j=0; j<2; ++j) {
////                x[i*nreact+j] = xprime[r*nreact+j];
////                xprime[r*nreact+j] = xprime[(nprime-1)*nreact+j];
////            }
////            nprime--;
////        }
////
////
////
//////        for (int i=0; i<dim; i++) {
//////            // ポアソン分布を定義
////////            poisson_distribution<int> distribution((double)x[i] / exp(phi * delta_t));
//////            binomial_distribution<> distribution(x[i], exp(-phi * init_delta_t));
//////            // 乱数を生成
//////            x[i] = distribution(engine);
////////            x[i] /= exp(const_f * delta_t);
//////
//////        }
////
////        total_time += delta_t;
////        total_dilution *= exp(phi * init_delta_t);
//        //delta_t = - init_delta_t * log(urd());
//
////        double gamma = - 0.05;
////
////        if (x[1] > x[2])
////            phi = 1. + gamma;
////        else
////            phi = 1. - gamma;
//////
////        x[0] = const_f * volume - x[1] - x[2];
////
////        cout << endl;
//
//        //x[0] += const_f *volume * delta_t;
//
//    }

    
   return time;
}

double average(double *x, int n){
    
    double sum=0;
    for(int i=0;i<n;i++)
        sum += x[i];
    sum/=n;
    
    return sum;
}

double standard_deviation(double *x, int n, double a){
    
    double sum=0;
    for(int i=0;i<n;i++)
        sum+=(x[i]-a)*(x[i]-a);
    sum/=n;
    
    return sqrt(sum);
    
}

void transition_time() {

    int nsamples = 10000;
    double cmp[nsamples];
    
//    int dim = 3;
//    int x[dim];
//
//    for(int i=0;i<dim;i++)
//        x[i]=0;
    
    for(const_f = 2.5; const_f > 0.0; const_f -= 0.05 ) {
        phi = const_f;
   // for(volume = 50; volume <= 1000; volume+=50){
    for(int n = 0; n < nsamples; ++n) {
        
        seed++;
        
//        for (int i = 0; i < dim; ++i)
//            x[i] = 0.;
//        x[2] = const_f / exp (delta_t * phi);

        cmp[n] = timeseries();
    }
    double avg = average(cmp, nsamples);
    double std = standard_deviation(cmp, nsamples, avg);
    //cout << volume << ' ' << avg << ' ' << std << endl;
    cout << const_f << ' ' << avg << ' ' << std << endl;
    }
    
}


int main(int argc, char *argv[]){
    
    double started_time= clock();
    
    int i=1;
    
    seed = atoi(argv[i++]);
    
    volume =atof(argv[i++]);
    
    init_delta_t= atof(argv[i++]);
    nsteps = atoi(argv[i++]);
    interval_time = atof(argv[i++]);
    ncells = atoi(argv[i++]);
    
    epsilon = atof(argv[i++]);
    const_k  = atof(argv[i++]);
    const_f = atof(argv[i++]);
    const_iota = atof(argv[i++]);
//    phi = atof(argv[i++]);
    phi = const_f;
    
    sim_type_flag = atoi(argv[i++]);
    
    cell_volumes = new double[ncells];
    cell_propensities = new double[ncells];
    cell_divisiontime = new double[ncells];

    if(sim_type_flag == 0)
        timeseries();
    
    if(sim_type_flag == 1)
        transition_time();
        
    cout << '#' << (clock() -started_time)/CLOCKS_PER_SEC << endl;
    
}


