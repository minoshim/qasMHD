#include "hmhd1d_class.hpp"

void HMHD1D::paras()
{
  // Simulation parameters
  // Arguments are the left and right boundaries of the physical domain (excluding ghost cells).
  setup_grid(+0.0,+1.0);
  
  // Boundary condition flag for ro,mx,my,mz,bx,by,bz,en
  // 0: periodic, +1: Neumann, -1: Dirichlet
  dnxs[0]=+0;			// ro
  dnxs[1]=+0;			// mx
  dnxs[2]=+0;			// my
  dnxs[3]=+0;			// mz
  dnxs[4]=+0;			// bx
  dnxs[5]=+0;			// by
  dnxs[6]=+0;			// bz
  dnxs[7]=+0;			// en

  // Hall parameters
  di=1e-2; // Ion inertial length
  de=dx*D_ELE;
}
