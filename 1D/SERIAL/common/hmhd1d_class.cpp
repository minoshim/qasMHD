#include "hmhd1d_class.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>

double HMHD1D::haldt()
{
  // Return time step for Hall term to satisfy CFL condition
  const double idx=1.0/dx;
  const double vphix=whistler_factor(idx);
  double vtmp=0.0,vmax=1.0;
  for (int i=xoff;i<nx-xoff;i++){
    if (!std::isfinite(ro[i]) || ro[i] <= 0.0){
      std::fprintf(stderr,"Invalid density in haldt(): i=%d, x=%.17g, rho=%.17g\n",
                   i,x[i],ro[i]);
      std::exit(EXIT_FAILURE);
    }
    hallv(i,idx);
    vtmp=std::fabs(hx[i])+vphix*std::fabs(cx[i]/ro[i]);
    if (!std::isfinite(vtmp)){
      std::fprintf(stderr,"Nonfinite wave speed in haldt(): i=%d, x=%.17g, speed=%.17g\n",
                   i,x[i],vtmp);
      std::exit(EXIT_FAILURE);
    }
    if (vtmp > vmax) vmax=vtmp;
  }
  return cfl*dx/vmax;
}

void HMHD1D::exec_(int flg)
{
  // Run simulation.
  // If flg=0, dt unchanged and output @ constant step
  // If flg=1, dt changed and output @ constant time

  if (n == 0) dout_();
  
  while(flg ? (tim < tmax) : (n < nmax)){
    const double dt_step=advance_time(flg);

    bound(val,nm,dnxs);

    // Sub-cycling of Hall term
    if (di != 0){
      const int hmax=1+static_cast<int>(dt_step/haldt());
      for (int h=0;h<hmax;h++){
	hall_(dt_step/hmax);
	bound(val,nm,dnxs);
      }
    }
    
    ideal(dt_step);
    setdt(flg*(n % 2 == 0));
    
    if ( (flg)?(tim >= trec):((n % nrec) == 0) ){
      cnt++;
      trec=(cnt+1.0)*dtrec;
      dout_();
    }
  }
}

HMHD1D::HMHD1D()
{
  // constructor  
  hx=new double[nx];
  hy=new double[nx];
  hz=new double[nx];
}

HMHD1D::~HMHD1D()
{
  // destructor  
  delete[] hx;
  delete[] hy;
  delete[] hz;
}
