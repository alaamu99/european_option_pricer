#include <iostream>
#include <cmath>
#include <iomanip>
#include <random>
#include <vector>
#include <fstream>
using namespace std;

const double pi = acos(-1.0);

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

double callDelta(double d1)
{
    return nCDF(d1);
}

double putDelta(double d1)
{
    return (nCDF(d1) - 1);
}

double nPDF(double x)
{
    double y;
    y = exp(-pow(x, 2)/2)/sqrt(2*pi);
    return y;
}

double Gamma(double d1, double s, double sigma, double T)
{
    return nPDF(d1)/(s*sigma*sqrt(T));      //same for both call and put
}

double Vega(double d1, double s, double T)
{
    return nPDF(d1)*s*sqrt(T);      //same for both call and put
}

double fdDelta(double s, double k, double r, double sigma, double T, double relBump)
{
    double h = (relBump*s)/100;
    double up_price, down_price, slope;
    up_price=bsCall(s+h, k, r, sigma, T);
    down_price=bsCall(s-h, k, r, sigma, T);
    slope = (up_price-down_price)/(2*h);
    cout << "Bump value: " << h << endl;
    return slope;
}

double fdGamma(double s, double k, double r, double sigma, double T, double relBump)
{
    double price_up, price_mid, price_down, slope;
    double h = (relBump * s)/100;
    price_up=bsCall(s+h, k, r, sigma, T);
    price_mid = bsCall(s, k, r, sigma, T);
    price_down = bsCall(s-h, k, r, sigma, T);
    slope = (price_up-2*price_mid+price_down)/pow(h, 2);
    cout << "Bump value: " << h << endl;
    return slope;

}

double fdVega(double s, double k, double r, double sigma, double T, double relBump)
{
    double vol_up, vol_down, h, slope;
    h=(relBump*s)/100;
    vol_up = bsCall(s, k, r, sigma+h, T);
    vol_down = bsCall(s, k, r, sigma-h, T);
    slope = (vol_up - vol_down)/(2*h);
    cout << "Bump value: " << h << endl;
    return slope;
}

double nextPrice(double s, double mu, double sigma, double dt, double z)
{
    double s_dt;
    s_dt = s*exp((mu - pow(sigma, 2)/2)*dt + sigma*sqrt(dt)*z);
    return s_dt;
}

double callDeltaFull(double s, double k, double r, double sigma, double tau)
{
    double d1;
    d1 = (log(s/k) + (r+0.5*pow(sigma, 2))*tau)/(sigma*sqrt(tau));
    return nCDF(d1);
}

double updateOnePath(double s, double r, double dt, double delta_today, double delta_yesterday, double B)
{
    B = B*exp(r*dt) - (delta_today - delta_yesterday)*s;
    return B;
}

double onePathHedge(double s, double k, double r, double sigma, double T, int N, double dt, mt19937& gen)
{
    double tau, t;
    double c_0;
    double delta_0;
    double B;
    double payOff = 0;
    double profitNlosses = 0;
    double delta;
    double z;
    tau = T - t;

    normal_distribution<double> N01(0.0, 1.0);

    c_0 = bsCall(s, k, r, sigma, T);
    delta_0 = callDeltaFull(s, k, r, sigma, T);
    B = c_0 - delta_0*s;
    

    for(int i=0; i<N; i++)
    {
        tau = T -(i+1)*dt;
        z = N01(gen);
        s = nextPrice(s, 0.05, 0.2, dt, z);
        if(i < N-1)
        {
            delta = callDeltaFull(s, k, r, sigma, tau);
            B = updateOnePath(s, r, dt, delta, delta_0, B);
            delta_0 = delta;
        }
        else
        {
            B = updateOnePath(s, r, dt, delta_0, delta_0, B);
        }
          if (i%100==0)
          {
            cout << "Stock Price: " << fixed << setprecision(2) << s << endl;
            cout << "Stock Delta: " << delta << endl;
          }
    }

    payOff = max(s-k, 0.0);
    profitNlosses = B + delta_0*s - payOff;

    cout << "Final s: " << fixed << setprecision(4) << s << endl;
    cout << "Payoff: " << fixed << setprecision(4) << payOff << endl;
    cout << "P&L: " << fixed << setprecision(4)<< profitNlosses << endl;

    return profitNlosses;
}

bool nextRegime(bool currentState, double pCalmToStressed, double pStressedToCalm, mt19937& gen)
{
    uniform_real_distribution <double> U01(0.0, 1.0);
    double u = U01(gen);

    if(currentState==0 && u<pCalmToStressed){
        return 1;
    }
    else if(currentState==1 && u<pStressedToCalm)
    {
        return 0;
    }
    else{
        return currentState;
    }
}

double onePathHedgeRegime(double s, double k, double r, double sigmaHedge,double sigmaCalm, double sigmaStressed, double pCalmToStressed, double pStressedToCalm, double T, int N, double dt, int mode, mt19937& gen)
{
    double tau, t;
    double c_0;
    double delta_0;
    double B;
    double payOff = 0;
    double profitNlosses = 0;
    double delta;
    double z;
    bool currentState = 0;
    double sigmaTrue;
    tau = T - t;
    double sPrev=0;
    double rToday=0;
    vector <double> returnRecord;
    double mean, variance, realisedVol;
    double mu = 0.05;
    double rSum;
    double sigmaUsed;

    normal_distribution<double> N01(0.0, 1.0);

    c_0 = bsCall(s, k, r, sigmaHedge, T);
    delta_0 = callDeltaFull(s, k, r, sigmaHedge, T);
    B = c_0 - delta_0*s;
    
    for(int i=0; i<N; i++)
    {
        tau = T -(i+1)*dt;
        z = N01(gen);
        realisedVol = sigmaHedge;
        currentState = nextRegime(currentState, pCalmToStressed, pStressedToCalm, gen);
        if(currentState == 1){sigmaTrue=sigmaStressed;}
        else{sigmaTrue=sigmaCalm;}
        sPrev = s;
        s = nextPrice(s, mu, sigmaTrue, dt, z);
        rToday = log(s/sPrev);
        returnRecord.push_back(rToday);
        if(returnRecord.size() > 20){returnRecord.erase(returnRecord.begin());}
        if(returnRecord.size() == 20)
        {
            rSum=0;
            variance=0;
            for(double ret : returnRecord){rSum += ret;}
            mean = rSum/20;
            for(double ret : returnRecord){variance += pow(ret - mean, 2);}
            variance = variance/19;
            realisedVol = sqrt(variance/dt);

        }
        //cout << "Returns today: " << rToday << endl;
        

        if(mode == 1)
        {
            if(i < N-1)
            {
                sigmaUsed = sigmaTrue;
                delta = callDeltaFull(s, k, r, sigmaTrue, tau);
                B = updateOnePath(s, r, dt, delta, delta_0, B);
                delta_0 = delta;
            }
            else
            {
                B = updateOnePath(s, r, dt, delta_0, delta_0, B);
            }
        }else if(mode == 2)
        {
            if(i < N-1)
            {
                sigmaUsed = realisedVol;
                delta = callDeltaFull(s, k, r, realisedVol, tau);
                B = updateOnePath(s, r, dt, delta, delta_0, B);
                delta_0 = delta;
            }
            else
            {
                B = updateOnePath(s, r, dt, delta_0, delta_0, B);
            }
        }
        else
        {
            if(i < N-1)
            {
                sigmaUsed = sigmaHedge;
                delta = callDeltaFull(s, k, r, sigmaHedge, tau);
                B = updateOnePath(s, r, dt, delta, delta_0, B);
                delta_0 = delta;
            }
            else
            {
                B = updateOnePath(s, r, dt, delta_0, delta_0, B);
            }
        }

        /***if (i%5==0)
    {
        cout << "Day: " << i << endl;
        cout << "regime: " << currentState << endl;
        cout << "True sigma: " << sigmaTrue << endl;
        cout << "Realised vol: " << realisedVol << endl;
        cout << "Sigma hedge: " << sigmaHedge << endl;
        cout << "Sigma used: " << sigmaUsed << endl;
    }***/
    }

    payOff = max(s-k, 0.0);
    profitNlosses = B + delta_0*s - payOff;

    //cout << "Final s: " << fixed << setprecision(4) << s << endl;
    //cout << "Payoff: " << fixed << setprecision(4) << payOff << endl;
    //cout << "P&L: " << fixed << setprecision(4)<< profitNlosses << endl;

    return profitNlosses;
}

int main()
{
    mt19937 gen(42);
    normal_distribution <double> N01(0.0, 1.0);

    double sigma = 0.227;
    double sigmaCalm = 0.15;
    double sigmaStressed = 0.35;
    double pCalmtoStressed = 0.02;
    double pStressedtoCalm = 0.05;
    double s = 100;
    double k = 100;
    double T = 0.5;
    double r = 0.05;
    int N = 126;
    int M = 1000;
    double mu = 0.05;
    double dt = T/N;
    bool currentState = 0;
    double mean,variance, sd;
    double sumOfPaths;
    double sumOfPathsSquared;
     /***
    double r = 0.05;
    double sigma = 0.2;
  
    cout << "Pricer ready ✅" << endl;
    //cout << nCDF(0) << endl;
    //cout << nCDF(1.96) << endl;
    double call, put;
    double D1, D2;

    D1 = d1(100, 100, 0.05, 0.2, 0.5);
    D2 = d2(100, 100, 0.05, 0.2, 0.5);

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

    for(int i=0; i<M; i++)
    {
        double pnl;
        pnl = onePathHedge(s, k, r, sigma, T, N, dt, gen);
        sumOfPaths += pnl;
        sumOfPathsSquared += pnl*pnl;
    }
    mean = sumOfPaths/M;
    variance = (sumOfPathsSquared/M) - mean*mean;
    sd = sqrt(variance);

    cout << "Mean: " << mean << endl;
    cout << "Variance: " << variance << endl;
    cout << "Standard deviation: " << sd << endl;***/



    /***cout << "Call price: " << fixed << setprecision(4) << call << endl;
    cout << "Put price: " << fixed << setprecision(4) << put << endl;
    cout << "Gap: " << parityCheck(call, put, 100, 100, 0.05, 0.5) << endl;
    cout << "MC price is: " << mcCall(100, 100, 0.05, 0.2, 0.5, 100000) << endl;

    cout << "Delta call: " << callDelta(D1) << endl;
    cout << "Delta put: " << putDelta(D1) << endl;
    cout << "Option Gamma: " << Gamma(D1, 100, 0.2, 0.5) << endl;
    cout << "Option Vega: " << Vega(D1, 100, 0.5) << endl;

    cout << "‼️ Please note that big bumps like 10% results in inacurate FD estimation\nPlease keep it under 0.01% ‼️"
    << endl <<"Finite difference delta results:\n" 
    << fixed << setprecision(6) << fdDelta(100, 100, 0.05, 0.2, 0.5, 0.01) << endl;

    cout << "Finite difference gamma results:\n" << fixed << setprecision(6) << fdGamma(100, 100, 0.05, 0.2, 0.5, 0.01) << endl;

    cout << "Finite difference vega results:\n" << fixed << setprecision(6) << fdVega(100, 100, 0.05, 0.2, 0.5, 0.01) << endl;***/

    //******The naive hedger with sixed sigma under different regimes******

    ofstream out("hedging_results.csv");
    if (!out.is_open()) {cerr << "Could not open file" << endl; return 1; }
    out << "scenario,hedger,pnl\n";

    for(double pCalmToStressed=0; pCalmToStressed<0.03;pCalmToStressed+=0.02){
        cout <<"****** Naive hedger ******" << endl;
        gen.seed(42);
        sumOfPaths=0;
        sumOfPathsSquared=0;
        for (int i=0; i<M; i++)
        {
            double pnl = 0;

            pnl = onePathHedgeRegime(s, k, r, sigma, sigmaCalm, sigmaStressed, pCalmToStressed, pStressedtoCalm, T, N, dt, 0,gen);
            sumOfPaths += pnl;
            sumOfPathsSquared += pnl*pnl;

            out << pCalmToStressed << ",naive," << pnl << "\n";     // in the naive loop
        }
        mean = sumOfPaths/M;
        variance = (sumOfPathsSquared/M) - mean*mean;
        sd = sqrt(variance);

        cout << "Mean " << mean << endl;
        cout << "Standard deviation: " << sd << endl;


        cout <<"****** Oracle hedger ******" << endl;
        gen.seed(42);
        sumOfPaths=0;
        sumOfPathsSquared=0;
        for (int i=0; i<M; i++)
        {
            double pnl = 0;

            pnl = onePathHedgeRegime(s, k, r, sigma, sigmaCalm, sigmaStressed, pCalmToStressed, pStressedtoCalm, T, N, dt, 1,gen);
            sumOfPaths += pnl;
            sumOfPathsSquared += pnl*pnl;

            out << pCalmToStressed << ",oracle," << pnl << "\n";    // in the oracle loop
        }
        mean = sumOfPaths/M;
        variance = (sumOfPathsSquared/M) - mean*mean;
        sd = sqrt(variance);

        cout << "Mean " << mean << endl;
        cout << "Standard deviation: " << sd << endl;

        cout <<"****** Realist hedger ******" << endl;
        gen.seed(42);
        sumOfPaths=0;
        sumOfPathsSquared=0;
        for (int i=0; i<M; i++)
        {
            double pnl = 0;

            pnl = onePathHedgeRegime(s, k, r, sigma, sigmaCalm, sigmaStressed, pCalmToStressed, pStressedtoCalm, T, N, dt, 2,gen);
            sumOfPaths += pnl;
            sumOfPathsSquared += pnl*pnl;

            out << pCalmToStressed << ",realist," << pnl << "\n";   // in the realist loop
        }
        mean = sumOfPaths/M;
        variance = (sumOfPathsSquared/M) - mean*mean;
        sd = sqrt(variance);

        cout << "Mean " << mean << endl;
        cout << "Standard deviation: " << sd << endl;
}

    out.close();

    return 0;
}