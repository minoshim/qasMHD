#include "hmhd2d_class.hpp"

void HMHD2D::paras()
{
  // Simulation parameters
  // Physical domain bounds (xmin, xmax, ymin, ymax), excluding ghost cells.
  // Shifts 0.0, 0.0 preserve this case's original coordinate convention.
  // setup_grid(0.0,2.0*M_PI,0.0,2.0*M_PI,0.0,0.0);
  setup_grid(0.0,1.0,0.0,1.0,0.0,0.0);
  
  // Boundary condition flag for ro,mx,my,mz,bx,by,bz,en
  // 0: periodic, +1: Neumann, -1: Dirichlet, +2: Open, -2: Zero fixed
  dnxs[0]=+0;			// ro
  dnxs[1]=+0;			// mx
  dnxs[2]=+0;			// my
  dnxs[3]=+0;			// mz
  dnxs[4]=+0;			// bx
  dnxs[5]=+0;			// by
  dnxs[6]=+0;			// bz
  dnxs[7]=+0;			// en

  dnys[0]=+0;			// ro
  dnys[1]=+0;			// mx
  dnys[2]=+0;			// my
  dnys[3]=+0;			// mz
  dnys[4]=+0;			// bx
  dnys[5]=+0;			// by
  dnys[6]=+0;			// bz
  dnys[7]=+0;			// en

  // Hall parameters
  di=1e-2*(5.0/3.0); // Ion inertial length
  de=dr*D_ELE;
}
