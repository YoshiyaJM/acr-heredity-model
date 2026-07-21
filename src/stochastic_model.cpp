//Azoarcus ribozyme recombination system with 2 types of mobile units (Stochastic)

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

using namespace std;
typedef unsigned long long ULL;


double epsilon ;
double const_k ;
double const_f ;
double const_iota=0.;

double gamma_const;

double phi_init;
double phi ;
int seed;

double volume;

double init_delta_t;
double interval_time = 0.01;
int nsteps;

int sim_type_flag;


std::uniform_real_distribution<> disReal(0.0, 1.0); // Range: [0.0, 1.0)
std::random_device rd;  // Seed generator
std::mt19937 gen(rd()); // Mersenne Twister engine seeded with random_device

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

//one step in the Gillespie algorithm
void step(double &t, int *x, double delta_t){

    double prob_0=0,prob[2];
    
    x[0] = volume - x[1] - x[2];

//
//    prob[0] = (double)x[0]* (epsilon+  (const_k+const_iota*.5)* x[1]/volume);
//    prob[1] = (double)x[0]* (epsilon+  (const_k-const_iota*.5)* x[2]/volume);
//
    
    if (x[0] <= 0) {
        t = DBL_MAX;
        return;
    }
    
    //quadratic reproduction rates
    prob[0] = (double)x[0] * (epsilon + (const_k+const_iota*.5) * x[1]/volume * (x[1]-1)/volume);
    prob[1] = (double)x[0] * (epsilon + (const_k-const_iota*.5) * x[2]/volume * (x[2]-1)/volume);
//
    for(int i=0;i<2;i++)
        prob_0+=prob[i];
    
    int i=0;
    double cmp = prob[0], rnd = prob_0*urd();
   // cout << cmp<<  ' ' << urd() << endl;

    while(cmp<rnd){
        i++;
        cmp+=prob[i];
    }
    
    //cout << i << endl;
    //cout << prob[1]<<  ' ' << prob[0] << endl;
    
    t+=-log(urd())/prob_0;

    if (t > delta_t)
        return;
    
    if(x[0]!=0){
        x[i+1]++;
        x[0]--;
    }

}

double timeseries(){
    
    mt19937 engine(seed);
    
    //double delta_t = - init_delta_t * log(urd());
    double delta_t = init_delta_t;
    double total_time = 0;
    
    int dim = 3;
    int x[dim];
    
    double total_dilution = 1;
    
    for(int i=0;i<dim;i++)
        x[i]=0;
    
//    double gamma_const = 0.05;

//    cout << x[1] << ' ' << x[2] << endl;
    if (x[1] > x[2]) {
        phi = phi_init - gamma_const;
    } else {
        phi = phi_init + gamma_const;
    }
    
    std::binomial_distribution<> distribution(volume, exp(-phi * init_delta_t));
    x[1] = distribution(engine);
    
    //x[1] =  (double)volume / exp(const_f * delta_t);
    
    x[0] = volume - x[1] - x[2];

    for(int s=0;s<nsteps;s++){
        
//        x[0] += const_f * volume;
        double prev_t = 0.;
        
       // cout << s << ' ' << x[0] << ' ' << x[2] << endl;
        
        double time =0;
        while(time < delta_t){
            step(time, x, delta_t);
            
            if(sim_type_flag == 1) {
                if ( x[1] <= x[2] && time < delta_t )
                    return total_time + time;
            }
            
            
//            if (sim_type_flag == 0 && time - prev_t > interval_time) {
//                prev_t = time;
//                if (time > delta_t)
//                    cout << total_time + delta_t <<  ' ' << x[0] <<' ' << x[1] << ' ' << x[2] << endl;
//                else
//                    cout << total_time + time <<  ' ' << x[0] <<' ' << x[1] << ' ' << x[2] << ' ' << total_dilution << endl;
//            }

        }
       cout << s <<  ' ' << x[0] <<' ' << x[1] << ' ' << x[2] << endl;
        

        
        if (x[1] > x[2]) {
            phi = phi_init - gamma_const;
        } else {
            phi = phi_init + gamma_const;
        }
        const double retention_probability = exp(-phi * init_delta_t);

        for(int i=1;i<dim;i++) {
            binomial_distribution<> distribution(x[i], retention_probability);
            x[i] = distribution(engine);
        }
        
        total_time += delta_t;
        total_dilution *= exp(phi * init_delta_t);
        //delta_t = - init_delta_t * log(urd());
        
//        double gamma_const = - 0.05;
//        
//        if (x[1] > x[2])
//            phi = 1. - gamma_const;
//        else
//            phi = 1. + gamma_const;
////
//        x[0] = const_f * volume - x[1] - x[2];
        
//        cout << endl;
        
        //x[0] += const_f *volume * delta_t;
        
    }

    
    return total_time;//nsteps * delta_t;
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


double histogram(){
    
    mt19937 engine(seed);
    
    //double delta_t = - init_delta_t * log(urd());
    double delta_t = init_delta_t;
    double total_time = 0;
    
    int dim = 3;
    int x[dim];
    
    double total_dilution = 1;
    
    for(int i=0;i<dim;i++)
        x[i]=0;
    
    int hist[(int)volume+1];
    for(int i = 0; i < (int)volume+1; ++i)
        hist[i] = 0;

    if (x[1] > x[2]) {
        phi = phi_init - gamma_const;
    } else {
        phi = phi_init + gamma_const;
    }
    
    std::binomial_distribution<> distribution(volume, exp(-phi * init_delta_t));
    x[1] = distribution(engine);
    
    x[0] = volume - x[1] - x[2];

    for(int s=0;s<nsteps;s++){
        
        double prev_t = 0.;
        
        double time =0;
        while(time < delta_t){
            step(time, x, delta_t);
        }
//       cout << s <<  ' ' << x[0] <<' ' << x[1] << ' ' << x[2] << endl;
//        cout << (int)((x[2] - x[1] + volume)/2.) << endl;
        hist[(int)((x[2] - x[1] + volume)/2.)]++;
        
        if (x[1] > x[2]) {
            phi = phi_init - gamma_const;
        } else {
            phi = phi_init + gamma_const;
        }
        const double retention_probability = exp(-phi * init_delta_t);

        for(int i=1;i<dim;i++) {
            binomial_distribution<> distribution(x[i], retention_probability);
            x[i] = distribution(engine);
        }
        
        total_time += delta_t;
        total_dilution *= exp(phi * init_delta_t);
        
    }

    for (int i = 0; i < volume+1; ++i) {
        //cout << gamma_const << ' ' << 2*(double)i/volume -1. << ' ' << (double)hist[i] / nsteps << endl;
        cout << volume << ' ' << 2*(double)i/volume -1. << ' ' << (double)hist[i] / nsteps * volume /2. << endl;
        
    }
    
    return total_time;//nsteps * delta_t;
}



int main(int argc, char *argv[]){
    
    double started_time= clock();
    
    int i=1;
    
     seed = atoi(argv[i++]);
    
    volume = atof(argv[i++]);
    
    init_delta_t= atof(argv[i++]);
    nsteps =  atoi(argv[i++]);
    
    epsilon = atof(argv[i++]);
    const_k  = atof(argv[i++]);
    const_f = atof(argv[i++]);
//    const_iota = atof(argv[i++]);
    gamma_const = atof(argv[i++]);
//    phi = atof(argv[i++]);
    phi_init = const_f;
    
    sim_type_flag = atoi(argv[i++]);

    if(sim_type_flag == 0)
        timeseries();
    
    if(sim_type_flag == 1)
        transition_time();
    
    if(sim_type_flag == 2) {
//        for (gamma_const = 0.001; gamma_const < 0.5; gamma_const *= 1.21) {
        for (volume = 10; volume < 2000.; volume *= 1.21) {
            volume = floor(volume);
            histogram();
            cout << endl << endl;
        }
        
    }
        
    cout << '#' << (clock() -started_time)/CLOCKS_PER_SEC << endl;
    
}


