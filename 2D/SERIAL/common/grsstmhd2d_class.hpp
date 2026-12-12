#ifndef QASMHD_GRSSTMHD2D_CLASS_HPP
#define QASMHD_GRSSTMHD2D_CLASS_HPP

#include "rsstmhd2d_class.hpp"

// RSST MHD with a prescribed, time-independent gravitational potential.
// The conserved total energy includes ro*phi_g; no self-gravity solver is provided.
class GRSSTMHD2D : public RSSTMHD2D{

public:
  GRSSTMHD2D();
  ~GRSSTMHD2D() override;
  void init_();                 // Problem-specific initial state and potential
  void setdt(int) override;

protected:
  // Non-virtual: both setdt() and ideal() explicitly use this conversion.
  void prmtv(int i)
  {
    prmtv_gravity(i);
  }

  // Problem-specific boundary conditions, implemented alongside init_().
  void bound(double *values[], int nvars,
             const int stxs[], const int dnxs[], const int stys[], const int dnys[]) override;
  void ideal(double) override;
  void dout_(int) override;
};

#endif
