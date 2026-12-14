#include "dmhd2d_class.hpp"
#include "mhd2d_io.hpp"

#include <cmath>
#include <limits>

void DMHD2D::ideal(double dt_step)
{
  const double dcmax=setdc();
  if (!std::isfinite(dcmax) || dcmax < 0.0) mpi2d_io::abort_run("Invalid dissipation coefficient.");
  if (dcmax <= 1e-15){
    MHD2D::ideal(dt_step);
    return;
  }

  const double ratio=6*dcmax*dt_step/(dr*dr);
  if (!std::isfinite(ratio) || ratio >= std::numeric_limits<int>::max()){
    mpi2d_io::abort_run("Dissipation substep count exceeds the supported integer range.");
  }
  const int nsub=1+static_cast<int>(ratio);
  const double dt_sub=dt_step/nsub;
  for (int sub=0;sub<nsub;sub++){
    MHD2D::ideal(dt_sub);
  }
}

DMHD2D::DMHD2D(int* argc, char*** argv, int mnp, bool use_viscosity, bool use_resistivity)
  : MHD2D(argc,argv,mnp)
{
  if (use_viscosity) nu=new double[nd]();
  if (use_resistivity) eta=new double[nd]();
}

DMHD2D::~DMHD2D()
{
  // destructor  
  delete[] nu;
  delete[] eta;
}
