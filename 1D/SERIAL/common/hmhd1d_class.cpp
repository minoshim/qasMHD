#include "hmhd1d_class.hpp"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace {

void check_inertial_lengths(double di, double de)
{
  if (!std::isfinite(di) || di < 0.0 || !std::isfinite(de) || de < 0.0){
    std::fprintf(stderr,"Invalid inertial lengths: di=%.17g, de=%.17g (expected finite, nonnegative values)\n",di,de);
    std::exit(EXIT_FAILURE);
  }
}

}

double HMHD1D::whistler_factor(double idx) const
{
  // Use the same wavenumber cap for the CFL speed and hyperdiffusion.
  check_inertial_lengths(di,de);
  if (!std::isfinite(idx) || idx <= 0.0){
    std::fprintf(stderr,"Invalid grid spacing in whistler_factor(): dx=%.17g\n",dx);
    std::exit(EXIT_FAILURE);
  }
  const double kgrid=M_PI*idx;
  // k/(1 + de^2 k^2) reaches its maximum 1/(2 de) at k = 1/de.
  const double kcap=(de > 0.0) ? std::min(kgrid,0.5/de) : kgrid;
  return di*kcap;
}

double HMHD1D::haldt()
{
  // Return time step for the split Hall solver.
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
  const double dt_hall=cfl*dx/vmax;
  if (!std::isfinite(dt_hall) || dt_hall <= 0.0){
    std::fprintf(stderr,"Invalid Hall time step in haldt(): dt=%.17g\n",dt_hall);
    std::exit(EXIT_FAILURE);
  }
  return dt_hall;
}

void HMHD1D::hall_subcycles(double dt_step)
{
  if (di == 0.0){
    // The ideal update can still use de for the electric-field correction.
    check_inertial_lengths(di,de);
    return;
  }
  if (!std::isfinite(dt_step) || dt_step <= 0.0){
    std::fprintf(stderr,"Invalid MHD time step in hall_subcycles(): dt=%.17g\n",dt_step);
    std::exit(EXIT_FAILURE);
  }
  const double ratio=dt_step/haldt();
  // Leave room for the extra substep before converting to int.
  if (!std::isfinite(ratio) || ratio >= std::numeric_limits<int>::max()){
    std::fprintf(stderr,"Hall substep count exceeds the supported integer range: ratio=%.17g\n",ratio);
    std::exit(EXIT_FAILURE);
  }
  const int hmax=1+static_cast<int>(ratio);
  const double dt_hall=dt_step/hmax;
  if (!std::isfinite(dt_hall) || dt_hall <= 0.0){
    std::fprintf(stderr,"Invalid Hall substep in hall_subcycles(): dt=%.17g\n",dt_hall);
    std::exit(EXIT_FAILURE);
  }
  // halls() fills the ghost cells at the end of each RK stage.
  for (int h=0;h<hmax;h++) halls(dt_hall);
}

HMHD1D::HMHD1D() : hall_velocity(3*static_cast<std::size_t>(nx))
{
  hx=hall_velocity.data();
  hy=hx+nx;
  hz=hy+nx;
}
