#include "dmhd2d_class.hpp"
#include "mhd2d_io.hpp"

#include <cmath>
#include <limits>

using namespace mpi2d_io;

void DMHD2D::dissipation_subcycles(double dt_step)
{
  const double dcmax=setdc();
  if (!std::isfinite(dcmax) || dcmax < 0.0) abort_run("Invalid dissipation coefficient.");
  if (dcmax > 1e-15){
    const double substeps=6*(dcmax*dt_step)/(dr*dr); // Same safety factor as 2D/SERIAL.
    if (!std::isfinite(substeps) || substeps >= std::numeric_limits<int>::max()){
      abort_run("Dissipation substep count exceeds the supported integer range.");
    }
    const int ncmax=1+static_cast<int>(substeps);
    const double dt_diff=dt_step/ncmax;
    for (int nc=0;nc<ncmax;nc++){
      bound(val,nm,stxs,dnxs,stys,dnys);
      dsptv(dt_diff);
    }
  }
}

DMHD2D::DMHD2D(int* argc, char*** argv, int mnp) : MHD2D(argc,argv,mnp)
{
  // constructor  
  nu=new double[nd];
  eta=new double[nd];
}

DMHD2D::~DMHD2D()
{
  // destructor  
  delete[] nu;
  delete[] eta;
}
