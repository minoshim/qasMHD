#include "gmhd2d_class.hpp"

GMHD2D::GMHD2D()
{
  phi_g=new double[nd]();
}

GMHD2D::~GMHD2D()
{
  delete[] phi_g;
}
