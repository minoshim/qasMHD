#ifndef _CLASS_HMHD1D_
#define _CLASS_HMHD1D_

#include <algorithm>
#include <cmath>

#include "mhd1d_class.hpp"

#ifndef D_ION
#define D_ION (0.0)
#endif

#ifndef D_ELE
#define D_ELE (0.0)
#endif

#ifndef HDCOEF
#define HDCOEF (0.0)
#endif

#ifndef HALLP
#define HALLP (0)
#endif

// Hall MHD1D

class HMHD1D: public MHD1D{

public:
  void paras();			// Set parameters
  double haldt();		// Return time step for Hall term
  void exec_(int);		// Run simulation
  HMHD1D();			// Constructor
  virtual ~HMHD1D();		// Destructor

protected:
  double *hx,*hy,*hz;		// Hall velocity
  double di,de; 		// Ion and "artificial" electron inertia lengths
  void hall_(double);		// Hall term solver
  void crcte(double *fbt, double *delta_fbt, int nm, const double *ro, int dnx);
  void crcte_pair(double *fx, double *delta) override;
  void enew2eorg(double*, double*, const double*, int); // Enew => Eorg, where (ro-de^2 \nabla^2) Enew = ro*Eorg
  void eorg2enew(double*, double*, const double*, int); // Eorg is original E-field, Enew is the field modified by electron inertia
  int eorg2enew_cg(double*, double*, const double*, int dnx); // Eorg => Enew by CG method

  void hallv(int i, double idx)
  {
    // Get Hall velocity -(di/n)*rotB
    constexpr auto func_rotc=(ODR <= 2) ? rotc : rotc_4th;
    double fac=di/ro[i];
    hx[i]=0.0;
    hy[i]=-fac*func_rotc(&cz[i],&cx[i],0.0,idx,0,1);
    hz[i]=-fac*func_rotc(&cx[i],&cy[i],idx,0.0,1,0);
  }

private:
  double whistler_factor(double idx) const
  {
    // The same wavenumber cap sets the Hall CFL step and the LF dissipation.
    const double kgrid=M_PI*idx;
    const double kpeak=(de != 0.0) ? std::min(kgrid,1.0/de) : kgrid;
    return di*kpeak;
  }
};

#endif
