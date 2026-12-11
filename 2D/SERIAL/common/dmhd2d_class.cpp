#include "dmhd2d_class.hpp"

void DMHD2D::dissipation_subcycles(double dt_step)
{
  const double dcmax=setdc();
  if (dcmax > 1e-15){
    const int ncmax=1+static_cast<int>(6*(dcmax*dt_step)/(dr*dr));
    const double dt_diff=dt_step/ncmax;
    for (int nc=0;nc<ncmax;nc++){
      bound(val,nm,stxs,dnxs,stys,dnys);
      dsptv(dt_diff);
    }
  }
}

DMHD2D::DMHD2D()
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
