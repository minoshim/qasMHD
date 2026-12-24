#include "hmhd1d_class.hpp"

#include <cmath>
#include <cstddef>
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

void HMHD1D::hall_subcycles(double dt_step)
{
  if (di == 0.0) return;
  const int hmax=1+static_cast<int>(dt_step/haldt());
  const double dt_hall=dt_step/hmax;
  // halls() fills the ghost cells at the end of each RK stage.
  for (int h=0;h<hmax;h++) halls(dt_hall);
}

HMHD1D::HMHD1D() : hall_velocity(3*static_cast<std::size_t>(nx))
{
  hx=hall_velocity.data();
  hy=hx+nx;
  hz=hy+nx;
}
