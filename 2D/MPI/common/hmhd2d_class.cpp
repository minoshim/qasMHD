#include "hmhd2d_class.hpp"
#include "mhd2d_io.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>

double HMHD2D::haldt(double *rate_out)
{
  if (!std::isfinite(dx) || dx <= 0.0 || !std::isfinite(dy) || dy <= 0.0){
    mhd2d_io::abort_run("Invalid grid spacing in haldt().");
  }
  const double idx=1.0/dx,idy=1.0/dy;
  // Oblique whistlers can reach |k| = pi*sqrt(1/dx^2 + 1/dy^2).
  const double vphi=whistler_factor(M_PI*std::abs(di)*std::hypot(idx,idy));
  double max_rate=std::max(idx,idy); // Unit speed floor, as in HMHD1D.

  for (int ss=0;ss<nd;ss++){
    if (!std::isfinite(ro[ss]) || ro[ss] <= 0.0){
      char message[128];
      std::snprintf(message,sizeof(message),"Invalid density in haldt(): i=%d, j=%d, rho=%.17g",ss%nx,ss/nx,ro[ss]);
      mhd2d_io::abort_run(message);
    }
  }
  for (int j=yoff;j<ny-yoff;j++){
    for (int i=xoff;i<nx-xoff;i++){
      const int ss=nx*j+i;
      hallv(ss,idx,idy,false); // Only hx and hy enter the 2D CFL condition.
      // Use the normal CT field and the smaller adjacent density at each face.
      const double xl=std::abs(bx[ss])/std::min(ro[ss-1],ro[ss]);
      const double xr=std::abs(bx[ss+1])/std::min(ro[ss],ro[ss+1]);
      const double yb=std::abs(by[ss])/std::min(ro[ss-nx],ro[ss]);
      const double yt=std::abs(by[ss+nx])/std::min(ro[ss],ro[ss+nx]);
      if (!std::isfinite(xl) || !std::isfinite(xr) || !std::isfinite(yb) || !std::isfinite(yt)){
        mhd2d_io::abort_run("Nonfinite magnetic field or whistler speed in haldt().");
      }
      const double sx=std::abs(hx[ss])+vphi*std::max(xl,xr);
      const double sy=std::abs(hy[ss])+vphi*std::max(yb,yt);
      const double rate=sx*idx+sy*idy;
      if (!std::isfinite(rate)) mhd2d_io::abort_run("Nonfinite Hall wave speed in haldt().");
      max_rate=std::max(max_rate,rate);
    }
  }
  // All ranks must enter the same number of Hall substeps and halo exchanges.
  mpi2d_io::check_mpi(MPI_Allreduce(MPI_IN_PLACE,&max_rate,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD),
                      "Hall wave-speed reduction failed.");
  const double dt_hall=cfl/max_rate;
  if (!std::isfinite(dt_hall) || dt_hall <= 0.0) mhd2d_io::abort_run("Invalid Hall time step in haldt().");
  if (rate_out) *rate_out=max_rate;
  return dt_hall;
}

void HMHD2D::hall_subcycles(double dt_step)
{
  if (di == 0.0) return;
  // Choose equal Hall substeps at the start of each MHD step.
  double max_rate;
  const double ratio=dt_step/haldt(&max_rate);
  if (!std::isfinite(ratio) || ratio >= std::numeric_limits<int>::max()){
    mhd2d_io::abort_run("Hall substep count exceeds the supported integer range.");
  }
  const int hmax=1+static_cast<int>(ratio);
  const double dt_hall=dt_step/hmax;
  if (dt_hall <= 0.0) mhd2d_io::abort_run("Hall substep underflow in hall_subcycles().");
  for (int h=0;h<hmax;h++) halls(dt_hall,max_rate);
}

HMHD2D::HMHD2D(int *argc, char ***argv, int mnp) : MHD2D(argc,argv,mnp)
{
  if (XMESH/mpi_numx < xoff || YMESH/mpi_numy < yoff){
    mhd2d_io::abort_run("Hall MHD needs at least one halo width of cells per rank in each direction.");
  }
  resize_work(hall_velocity,3*static_cast<std::size_t>(nd));
  hx=hall_velocity.data();
  hy=hx+nd;
  hz=hy+nd;
}
