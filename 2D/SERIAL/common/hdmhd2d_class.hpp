#ifndef QASMHD_HDMHD2D_CLASS_HPP
#define QASMHD_HDMHD2D_CLASS_HPP

#include "hmhd2d_class.hpp"
#include "dmhd2d_class.hpp"

// Hall and dissipative updates act on the same MHD2D state.
class HDMHD2D: public HMHD2D, public DMHD2D{

public:
  using DMHD2D::DMHD2D;
  void paras();                 // Case-specific grid, boundaries and Hall parameters
  using DMHD2D::init_;          // Also initializes the dissipation coefficients
};

#endif
