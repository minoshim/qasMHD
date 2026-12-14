#include "dmhd2d_class.hpp"
#include "mhd2d_io.hpp"

#include <cmath>
#include <limits>

void DMHD2D::limit_dissipation_dt()
{
  if (!nu && !eta) return;
  const double dcmax=setdc();
  if (!std::isfinite(dcmax) || dcmax < 0.0) serial2d_io::abort_run("Invalid dissipation coefficient.");
  if (dcmax <= 1e-15) return;

  const double ratio=6*dcmax*dt/(dr*dr);
  if (!std::isfinite(ratio) || ratio < 0.0 || ratio >= std::numeric_limits<int>::max()){
    serial2d_io::abort_run("Invalid dissipation time step divisor.");
  }
  const int nsub=1+static_cast<int>(ratio);
  dt/=nsub;
}

DMHD2D::DMHD2D(bool use_viscosity, bool use_resistivity)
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
