#include "hdmhd2d_class.hpp"

int main()
{
  HDMHD2D mhd2d;
  mhd2d.paras();		// Set parameters
  mhd2d.init_();		// Set initial condition
  mhd2d.setdt(1);		// Set the initial CFL step
  mhd2d.exec_(1);		// Run with a variable time step

  return 0;
}
