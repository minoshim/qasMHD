#ifndef _CLASS_MHD2D_
#define _CLASS_MHD2D_

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "mhd_class.hpp"
#include "mhd2d_io.hpp"
#include "mympi_class.hpp"
#include "mymacros.hpp"

#ifndef MUSCL_LIMITER
#define MUSCL_LIMITER (0)
#endif

namespace mhd2d_io = mpi2d_io;

static_assert(RMN >= 0 && RMN <= 3, "RMN must be between 0 and 3");
static_assert(ODR >= 1 && ODR <= 4, "ODR must be between 1 and 4");
static_assert(R_K >= 1 && R_K <= 3, "R_K must be between 1 and 3");
static_assert(MNP_X >= 1 && MNP_Y >= 1, "MNP_X/Y must be positive");

class MHD2D : public MYMPI, public MHD{

public:
  const int xoff=4,yoff=xoff;		// Number of ghost cells in each side
  const int mpi_numx=MNP_X;		// Number of MPI processes in X
  const int mpi_numy=MNP_Y;		// Number of MPI processes in Y
  const int mnp=MNP_X*MNP_Y;			// Number of MPI processes
  const int mpi_ranx=mpi_rank%mpi_numx;
  const int mpi_rany=mpi_rank/mpi_numx;
  const int nx=(XMESH+mpi_ranx)/mpi_numx+2*xoff;
  const int ny=(YMESH+mpi_rany)/mpi_numy+2*yoff;
  const int nd=nx*ny;
  const int nout=N_OUT;		// Number of output
  const double dtrec=DTREC;	// Time step for output
  const double tmax=dtrec*nout;	// Maximum simulation time
  const double cfl=CFL;		// CFL value
  virtual void setdt(int);	// Set time step dt
  void paras();			// Set parameters
  void init_();			// Set initial condition
  virtual void exec_(int);	// Run simulation
  MHD2D(int*, char***, int);	// Constructor
  virtual ~MHD2D();		// Destructor
  double getdt()		// Get dt
  {
    return dt;
  }
  double getlx()		// Get domain length in x
  {
    return xmax-xmin;
  }
  double getly()		// Get domain length in y
  {
    return ymax-ymin;
  }
  
protected:
  static constexpr auto interpol=make_interpol(MUSCL_LIMITER);

  double xmin,xmax,dx,ymin,ymax,dy,dr,dt; // Left/rightmost x and y values, grid size, time step
  std::string fildir="./dat/";	// Directory for output
  int cnt=0,n=0;		// Counters
  bool dt_initialized=false;	// Whether output intervals have been initialized
  int nrec=1;			// Steps per output for fixed dt (initialized in initialize_dt)
  int nmax=nout;		// Maximum step for fixed dt (initialized in initialize_dt)
  double tim=0.0;		// Simulation time
  double trec=dtrec;		// Time for next record
  // Physical domain bounds exclude ghost cells; shifts are measured in cell widths.
  // Use 0.5 for cell-centered coordinates, or 0.0 for the existing OTvortex grid.
  // Each rank uses the global bounds to compute its local coordinates.
  void setup_grid(double xmin_value, double xmax_value,
                  double ymin_value, double ymax_value,
                  double xshift=0.5, double yshift=0.5);

  // Call outside OpenMP regions or in a single region. Failure stops all ranks.
  template<class T>
  void resize_work(std::vector<T>& work, std::size_t required_size)
  {
    if (work.size() == required_size) return;
    try{
      work.resize(required_size);
    } catch (...){
      std::fprintf(stderr,"Rank %d: cannot allocate MHD2D workspace (%zu elements).\n",
                   mpi_rank,required_size);
      MPI_Abort(MPI_COMM_WORLD,MPI_ERR_NO_MEM);
      std::abort();
    }
  }

  virtual void bound(double *val[], int nm,
	     const int stxs[], const int dnxs[], const int stys[], const int dnys[]); // Set boundary condition
  virtual void hall_subcycles(double) {}         // Before the ideal step in Hall MHD
  virtual void limit_dissipation_dt() {} // DMHD2D limits the CFL step for viscosity and resistivity
  virtual void ideal(double);	// MHD solver with optional viscosity and resistivity
  // The whole RK team calls this hook. Hall MHD uses 3*nd shared scratch entries
  // to correct the face induction/energy fluxes and the corner electric field.
  virtual void crcte(double *fx_bz, double *fy_bz, double *fx_en, double *fy_en,
                     double *ez, int stride, double *delta) {}
  virtual void dout_(int);	// Output data
  virtual double max_wave_speed(); // Rank-local maximum speed for the CFL time step
  template<bool Gravity, class FastSpeed>
  double max_wave_speed_impl(FastSpeed fast_speed);
  int bkup_(int flg);         // Load (0) or save (1); collect status across ranks
  void initialize_dt();      // Initialize output intervals for a new calculation
  void prepare_run(int flg);  // Load and validate a restart, or initialize a new run
  void check_time_parameters() const;
  void check_step() const;
  void check_restart_state() const;

private:
  template<bool Gravity, bool Dissipation>
  void ideal_impl(double dt);
  template<bool Viscosity, bool Resistivity>
  void add_dissipative_fluxes(double *fx, double *fy, double *ez, double *work);
};

template<bool Gravity, class FastSpeed>
double MHD2D::max_wave_speed_impl(FastSpeed fast_speed)
{
  double vmax=1.0;
  for (int j=yoff;j<ny-yoff;j++){
    for (int i=xoff;i<nx-xoff;i++){
      const int ss=nx*j+i;
      cx[ss]=0.5*(bx[ss]+bx[ss+stxs[4]]);
      cy[ss]=0.5*(by[ss]+by[ss+nx*stys[5]]);
      if constexpr (Gravity){
        MHD::prmtv_gravity(ss);
        if (!std::isfinite(ro[ss]) || ro[ss] <= 0.0 ||
            !std::isfinite(pr[ss]) || pr[ss] <= 0.0){
          mhd2d_io::abort_run("Gravity requires finite, positive density and pressure in setdt().");
        }
      } else{
        MHD::prmtv(ss);
      }
      const double speed=std::sqrt(vx[ss]*vx[ss]+vy[ss]*vy[ss])+fast_speed(ss);
      if (!std::isfinite(speed)) mhd2d_io::abort_run("Nonfinite wave speed in setdt().");
      if (speed > vmax) vmax=speed;
    }
  }
  return vmax;
}

#endif
