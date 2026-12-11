#include "hmhd1d_class.hpp"

void HMHD1D::paras()
{
  // Simulation parameters
  // Arguments are the left and right boundaries of the physical domain (excluding ghost cells).
  setup_grid(-0.5,+0.5);
  
  // Boundary condition flag for ro,mx,my,mz,bx,by,bz,en
  // 0: periodic, +1: Neumann, -1: Dirichlet
  dnxs[0]=+1;			// ro
  dnxs[1]=+1;			// mx
  dnxs[2]=+1;			// my
  dnxs[3]=+1;			// mz
  dnxs[4]=+1;			// bx
  dnxs[5]=+1;			// by
  dnxs[6]=+1;			// bz
  dnxs[7]=+1;			// en

  // Hall parameters
  di=1e-3; // Ion inertial length
  de=dx*D_ELE;
}
