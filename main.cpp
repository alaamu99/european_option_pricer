#include <iostream>
#include <cmath>
#include <iomanip>
#include <random>
using namespace std;

double nCDF(double x)
    {
        double y;
        y=0.5*erfc(-x/sqrt(2));
        return y;
    }

double d1(double s, double k, double r, double sigma, double T)
{
    double result;
    result = (log(s/k) + (r+0.5*pow(sigma, 2))*T)/(sigma*sqrt(T));
    return result; 
}

double d2(double s, double k, double r, double sigma, double T)
{
    double result;
    result = d1(s, k, r, sigma, T) - sigma*sqrt(T);
    return result;
}

double bsCall(double s, double k, double r,double sigma, double T)
{
    double call;
    call = s*nCDF(d1(s, k, r, sigma, T)) - k*exp(-r*T)*nCDF(d2(s, k, r, sigma, T));
    return call;
}

double bsPut(double s, double k, double r, double sigma, double T)
{
    double put;
    put = k*exp(-r*T)*nCDF(-d2(s, k, r, sigma, T)) - s*nCDF(-d1(s, k, r, sigma, T));
    return put;
}

double parityCheck(double call, double put, double s, double k, double r, double T)
{
    double result1, result2;
    result1 = call - put;
    result2 = s-k*exp(-r*T);
    return result1 - result2;
}

double mcCall(double s, double k, double r, double sigma, double T, int nSims)
{
    mt19937 gen(42);
    normal_distribution<double> N01(0.0, 1.0);
    double z, ST;

    double sumPayOff = 0.0;
    for(int i=0; i<nSims; i++)
    {
        z = N01(gen);
        ST = s*exp((r-0.5*pow(sigma,2))*T + sigma*sqrt(T)*z);
        sumPayOff += max(ST - k, 0.0);
    }
    return exp(-r*T)*sumPayOff/nSims;
}

int main()
{
    cout << "Pricer ready ✅" << endl;
    //cout << nCDF(0) << endl;
    //cout << nCDF(1.96) << endl;
    double call, put;

    call = bsCall(100, 100, 0.05, 0.2, 0.5);
    put = bsPut(100, 100, 0.05, 0.2, 0.5);

    int simSizes[] = {1000, 10000, 100000, 1000000};
    int n = sizeof(simSizes)/sizeof(simSizes[0]);
    for(int i=0; i<n; i++)
    {
        int N = simSizes[i];
        double mc = mcCall(100, 100, 0.05, 0.2, 0.5, N);
        double error = fabs(mc - call);
        cout << "N: " << N << " " << "MC: " << mc << " " << "error: " << error << endl;
    }

    cout << "Call price: " << fixed << setprecision(2) << call << endl;
    cout << "Put price: " << fixed << setprecision(2) << put << endl;
    cout << "Gap: " << parityCheck(call, put, 100, 100, 0.05, 0.5) << endl;
    cout << "MC price is: " << mcCall(100, 100, 0.05, 0.2, 0.5, 100000) << endl;

    return 0;
}