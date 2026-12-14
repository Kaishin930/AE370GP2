// BDF2 implementation of panel_charge.solve_pass for peak and profile studies.
// The two zero edges and uniform forcing give mirror symmetry. Solve nodes
// 1..n/2, with twice the left neighbor coefficient in the center equation.
#include <algorithm>
#include <cmath>
#include <vector>
using std::vector;

static int solve_panel(int n, int steps, double dt, double dx, double C,
                     double D, double lambda, double bus,
                     const double *forcing, double *peaks, double *profile, double last) {
    int m=n/2;
    vector<double> prev(m), older(m), w(m), rhs(m), inv(m), lin(m), z(m);
    double vmax=0, qmax=0;
    for(int k=1;k<=steps;k++) {
        double h=(k==1 ? dt : 2*dt);
        double a=k==1 ? 1 : 3, b=k==1 ? 1 : 4, c=k==1 ? 0 : 1;
        // Same short final interval as panel_charge.solve_pass for round dt tests.
        bool shortened=k==steps && last<dt && k>1;
        if(shortened) {
            double ratio=last/dt;
            a=(1+2*ratio)/(1+ratio);
            b=1+ratio;
            c=ratio*ratio/(1+ratio);
            h=last;
        }
        double r=h*D/(dx*dx), diag=a+h*lambda+2*r;
        const double *f=forcing+3*k;
        double ion=h*f[0]/C, j0=h*f[1]/C, alpha=f[2];
        if(k<=2 || shortened) {
            for(int i=0;i<m;i++) {
                double sub=(i==m-1 ? 2*r : r);
                lin[i]=1/(diag-(i ? sub*r*lin[i-1] : 0));
            }
        }
        // Backward Euler startup, then BDF2. First solve the linear part.
        for(int i=0;i<m;i++) {
            rhs[i]=ion+(b*prev[i]-c*older[i]);
            double sub=(i==m-1 ? 2*r : r);
            w[i]=(rhs[i]+(i ? sub*w[i-1] : 0))*lin[i];
        }
        for(int i=m-2;i>=0;i--) w[i]+=r*lin[i]*w[i+1];
        // At alpha*(V+bus) < -60 the electron term is below roundoff
        // relative to ion current for this IRI dataset.
        if(alpha*(*std::max_element(w.begin(),w.end())+bus)>=-60) {
            w=prev;
            for(int it=0;it<40;it++) {
                for(int i=0;i<m;i++) {
                    double x=alpha*(w[i]+bus);
                    double e=x < -60 ? 0 : j0*std::exp(std::min(x,0.0));
                    double slope=e*alpha, loss=x<=0 ? e : j0*(1+x);
                    double sub=(i==m-1 ? 2*r : r);
                    inv[i]=1/(diag+slope-(i ? sub*r*inv[i-1] : 0));
                    z[i]=(rhs[i]-loss+slope*w[i]+(i ? sub*z[i-1] : 0))*inv[i];
                }
                for(int i=m-2;i>=0;i--) z[i]+=r*inv[i]*z[i+1];
                double err=0,scale=0;
                for(int i=0;i<m;i++) {
                    err=std::max(err,std::abs(z[i]-w[i]));
                    scale=std::max(scale,std::abs(z[i]));
                }
                z.swap(w);
                if(err<=1e-10*(1+scale)) break;
                if(it==39) return k;
            }
        }
        double total=0;
        for(double v:w) {
            total+=v;
            vmax=std::max(vmax,std::abs(v));
        }
        if(!std::isfinite(total)) return k;
        qmax=std::max(qmax,std::abs(2*total-w.back()));
        if(profile) {
            for(int i=0;i<m;i++) profile[i+1]=std::max(profile[i+1],std::abs(w[i]));
        }
        older.swap(prev);
        prev.swap(w);
    }
    peaks[0]=vmax;
    peaks[1]=C*dx*qmax;
    return 0;
}

extern "C" int sweep(int n, int steps, double dt, double dx, double C,
                     double D, double lambda, double bus,
                     const double *forcing, double *peaks) {
    return solve_panel(n,steps,dt,dx,C,D,lambda,bus,forcing,peaks,nullptr,dt);
}

extern "C" int envelope(int n, int steps, double dt, double dx, double C,
                        double D, double lambda, double bus,
                        const double *forcing, double *profile, double last) {
    double peaks[2];
    return solve_panel(n,steps,dt,dx,C,D,lambda,bus,forcing,peaks,profile,last);
}
