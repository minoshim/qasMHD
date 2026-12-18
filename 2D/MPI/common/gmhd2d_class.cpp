#include "gmhd2d_class.hpp"
#include "mhd2d_io.hpp"

using namespace mhd2d_io;

GMHD2D::GMHD2D(int* argc, char*** argv, int mnp) : MHD2D(argc,argv,mnp)
{
  try{
    phi_g=new double[nd]();
  } catch (...){
    abort_run("Cannot allocate gravitational potential.",MPI_ERR_NO_MEM);
  }
}

GMHD2D::~GMHD2D()
{
  delete[] phi_g;
}
