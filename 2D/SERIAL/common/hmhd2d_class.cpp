#include "hmhd2d_class.hpp"
#include "mhd2d_io.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <limits>

double HMHD2D::haldt()
{
  if (!std::isfinite(dx) || dx <= 0.0 || !std::isfinite(dy) || dy <= 0.0){
    serial2d_io::abort_run("Invalid grid spacing in haldt().");
  }
  const double idx=1.0/dx,idy=1.0/dy;
  // Oblique whistlers can reach |k| = pi*sqrt(1/dx^2 + 1/dy^2).
  const double vphi=whistler_factor(M_PI*std::abs(di)*std::hypot(idx,idy));
  double max_rate=std::max(idx,idy); // Unit speed floor, as in HMHD1D.

  for (int ss=0;ss<nd;ss++){
    if (!std::isfinite(ro[ss]) || ro[ss] <= 0.0){
      std::fprintf(stderr,"Invalid density in haldt(): i=%d, j=%d, rho=%.17g\n",ss%nx,ss/nx,ro[ss]);
      std::exit(EXIT_FAILURE);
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
        serial2d_io::abort_run("Nonfinite magnetic field or whistler speed in haldt().");
      }
      const double sx=std::abs(hx[ss])+vphi*std::max(xl,xr);
      const double sy=std::abs(hy[ss])+vphi*std::max(yb,yt);
      const double rate=sx*idx+sy*idy;
      if (!std::isfinite(rate)) serial2d_io::abort_run("Nonfinite Hall wave speed in haldt().");
      max_rate=std::max(max_rate,rate);
    }
  }
  const double dt_hall=cfl/max_rate;
  if (!std::isfinite(dt_hall) || dt_hall <= 0.0) serial2d_io::abort_run("Invalid Hall time step in haldt().");
  return dt_hall;
}

void HMHD2D::exec_(int flg)
{
  // Fixed or variable MHD step, with the same output schedule as MHD2D.

  initialize_dt();
  if (n == 0) dout_(0);

  clock_t stim=clock();
  while(flg ? (tim < tmax) : (n < nmax)){
    check_step();
    ++n;
    const double remaining=tmax-tim;
    const bool last_step=flg && dt >= remaining;
    const double dt_step=last_step ? remaining : dt;
    if (flg){
      tim=last_step ? tmax : tim+dt_step;
    } else{
      tim=(n == nmax) ? tmax : n*dt;
    }

    bound(val,nm,stxs,dnxs,stys,dnys);
    if (di != 0.0){
      // As in 1D, choose equal Hall substeps at the start of this MHD step.
      const double ratio=dt_step/haldt();
      if (!std::isfinite(ratio) || ratio >= std::numeric_limits<int>::max()){
        serial2d_io::abort_run("Hall substep count exceeds the supported integer range.");
      }
      const int hmax=1+static_cast<int>(ratio);
      const double dt_hall=dt_step/hmax;
      if (dt_hall <= 0.0) serial2d_io::abort_run("Hall substep underflow in exec_().");
      for (int h=0;h<hmax;h++) hall_(dt_hall);
    }
    ideal(dt_step);

    setdt(flg*(n % 2 == 0));

    if (flg ? (tim >= trec) : ((n % nrec) == 0)){
      cnt++;
      trec=(cnt+1)*dtrec;
      dout_(1);
    }
  }
  clock_t etim=clock();
  printf("CPU time = %f sec.\n",(double)(etim-stim)/CLOCKS_PER_SEC);
}

HMHD2D::HMHD2D():
  hx(new double[3*static_cast<std::size_t>(nd)]{}),hy(hx+nd),hz(hy+nd)
{
  // All three components share one allocation owned by hx.
}

HMHD2D::~HMHD2D()
{
  delete[] hx;
}
