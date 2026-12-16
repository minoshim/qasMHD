#include "mhd2d_class.hpp"

void MHD2D::init_()
{
  // Orszag-Tang vortex
  int i,j;
  for (j=0;j<ny;j++){
    for (i=0;i<nx;i++){
      int ss=nx*j+i;
      ro[ss]=gam*gam;
      vx[ss]=-sin(2.0*M_PI*y[j]);
      vy[ss]=+sin(2.0*M_PI*x[i]);
      vz[ss]=0.0;
      bx[ss]=-sin(2.0*M_PI*y[j]);
      by[ss]=+sin(4.0*M_PI*x[i]);
      bz[ss]=0.0;
      pr[ss]=gam;
      cx[ss]=bx[ss];
      cy[ss]=by[ss];

      // The MHD2D constructor sets cz=bz.
      cnsvt(ss);
    }
  }

  // Boundary condition
  bound(val,nm,stxs,dnxs,stys,dnys);
}
