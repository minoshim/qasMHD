#ifndef QASMHD_HMHD2D_CLASS_HPP
#define QASMHD_HMHD2D_CLASS_HPP

#include <algorithm>
#include <cmath>
#include <vector>

#include "mhd2d_class.hpp"

#ifndef D_ELE
#define D_ELE (0.0)
#endif

#ifndef HDCOEF
#define HDCOEF (0.0)
#endif

#ifndef HALLP
#define HALLP (0)
#endif

class HMHD2D: virtual public MHD2D{

public:
  void paras();                 // Case-specific parameters, including di and de
  double haldt();               // Hall CFL step, given filled magnetic and density ghosts
  HMHD2D(int*, char***, int);
  virtual ~HMHD2D() override=default;

protected:
  void hall_subcycles(double dt_step) override;
  double *hx,*hy,*hz; // Cell-centered Hall velocity
  double di=0.0,de=0.0;         // Ion and artificial electron inertial lengths
  static constexpr int auto_electric_bc=999; // Outside the MHD boundary flag range
  int ednxs[3]={auto_electric_bc,auto_electric_bc,auto_electric_bc}; // Ex, Ey, Ez
  int ednys[3]={auto_electric_bc,auto_electric_bc,auto_electric_bc};
  // Advance one Hall substep. The caller supplies a Hall-stable dt and filled ghosts.
  void hall_(double dt);
  void halls(double dt);        // Skew-symmetric Hall solver with fixed pressure and RK3
  void crcte(double *fx_bz, double *fy_bz, double *fx_en, double *fy_en,
             double *ez, int stride, double *delta) override;

  void hallv(int ss)
  {
    hallv(ss,1.0/dx,1.0/dy);
  }

private:
  std::vector<double> hall_velocity; // Owns hx, hy and hz
  std::vector<double> electric_work; // One CG workspace per rank, reused by omp single
  int electric_bc(int axis, int component) const;
  void report_electric_bc_error() const;
  void eorg2enew_cg(double *field, int stride, double *delta,
                    int stx, int sty, int dnx, int dny);
  double whistler_factor(double grid_limit) const
  {
    return de > 0.0 ? std::min(grid_limit,std::abs(di)/de) : grid_limit;
  }
  static constexpr auto func_rotc=(ODR <= 2) ? rotc : rotc_4th;

  // h = -(di/rho) curl(B) with d/dz = 0. Grid sweeps reuse idx and idy.
  void hallv(int ss, double idx, double idy, bool include_hz=true)
  {
    const double fac=di/ro[ss];
    // The absent z derivatives need no centered Bx or By for the in-plane drift.
    const double zero=0.0;
    hx[ss]=-fac*func_rotc(&zero,&cz[ss],idy,0.0,nx,0);
    hy[ss]=-fac*func_rotc(&cz[ss],&zero,0.0,idx,0,1);
    if (include_hz) hz[ss]=-fac*func_rotc(&cx[ss],&cy[ss],idx,idy,1,nx);
  }
};

#endif
