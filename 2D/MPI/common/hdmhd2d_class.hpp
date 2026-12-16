#ifndef QASMHD_HDMHD2D_CLASS_HPP
#define QASMHD_HDMHD2D_CLASS_HPP

#include "hmhd2d_class.hpp"
#include "dmhd2d_class.hpp"

// Hall and dissipative updates act on the same MHD2D state.
class HDMHD2D: public HMHD2D, public DMHD2D{

public:
  // The most derived class initializes the shared virtual MHD2D base (and MPI) once.
  HDMHD2D(int *argc, char ***argv, int mnp, bool use_viscosity=true, bool use_resistivity=true)
    : MHD2D(argc,argv,mnp), HMHD2D(argc,argv,mnp),
      DMHD2D(argc,argv,mnp,use_viscosity,use_resistivity) {}
  using HMHD2D::paras;          // Case-specific grid, boundaries and Hall parameters
  using DMHD2D::init_;          // Also initializes the dissipation coefficients
};

#endif
