#ifndef QASMHD_RMI2D_CLASS_HPP
#define QASMHD_RMI2D_CLASS_HPP

#include "mhd2d_class.hpp"
#include <random>
#include <vector>

class RMI2D : public MHD2D{

public:
  RMI2D(int* argc, char*** argv, int mnp) : MHD2D(argc,argv,mnp) {}
  void init_();			// Set initial condition and inflow parameters
  void exec_(int) override;	// Run with one inflow realization per time step

protected:
  struct InflowParameters{
    double rho,rho_noise;
    double vx,vy,vz;
    double pressure;
    double bx,by,bz;
  };
  InflowParameters inflow={};
  // Seed once in init_(); continue the same per-instance stream for inflow updates.
  std::mt19937 noise_engine;
  std::vector<double> inflow_ro; // Upper ghost-cell densities, held through all RK stages

  void bound(double *values[], int nvars,
	     const int stxs[], const int dnxs[], const int stys[], const int dnys[]) override;
  // No default argument: the six-argument override above selects refresh_inflow=false.
  void bound(double *values[], int nvars,
	     const int stxs[], const int dnxs[], const int stys[], const int dnys[],
	     bool refresh_inflow);
  void apply_inflow(bool);
  void apply_inflow_center(); // Only modifies the auxiliary cell-center magnetic field
};

#endif
