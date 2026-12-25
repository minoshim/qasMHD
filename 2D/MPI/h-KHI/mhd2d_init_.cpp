#include "mhd2d_class.hpp"
#include "mhd2d_io.hpp"

#include <ctime>
#include <random>
#include <vector>

void MHD2D::init_()
try
{
  // KH instability
  int i,j;
  // Initial condition parameters
  const double beta=1e3;	// Ambient plasma beta
  const double angle_u=0.0;	// B field angle in upper domain. 90deg: B=Bz, 0deg: B=Bx
  const double angle_l=angle_u;	// B field angle in lower domain.
  const double vamp=0.5;	// Shear velocity amplitude
  const int nmode=1;		// Number of mode for perturbation
  const double wlen=getlx()/nmode;
  const double lambda=0.05*getlx();	// Shear layer width
  const double s0=ymin+0.5*getly(); // Shear position
  const double ro_u=1.0;	// Density in upper domain
  const double ro_l=1.0;	// Density in lower domain
  const double b0=1.0;		// B field strength
  const double pr0=0.5*beta*b0*b0; // Pressure
  const double dv=0.01;		// Perturbation amplitude

  std::vector<double> dvy;
  resize_work(dvy,nx); // Allocation failure must stop all ranks.
#if (RANDOM)
  // For reproducible runs, replace std::time(nullptr) with a fixed seed.
  unsigned seed=0;
  if (mpi_rank == 0) seed=static_cast<unsigned>(std::time(nullptr));
  mpi2d_io::check_mpi(MPI_Bcast(&seed,1,MPI_UNSIGNED,0,MPI_COMM_WORLD),
                      "Random seed broadcast failed.");
  // The same X subdomain uses the same stream, independent of Y rank.
  std::seed_seq seeds{seed,static_cast<unsigned>(mpi_ranx)};
  std::mt19937 engine(seeds);
#endif
  
  for (i=0;i<nx;i++){
    dvy[i]=0.0;
#if (RANDOM)
    double dvpara[2]={0,dv};
    dvy[i]+=rand_noise_mt(dvpara,engine); // Multiple mode perturbation
#else
    dvy[i]+=dv*sin(2*M_PI*x[i]/wlen); // Single mode perturbation
#endif    
  }
  
  for (j=0;j<ny;j++){
    double angle=0.5*((angle_u+angle_l)+(angle_u-angle_l)*tanh((y[j]-s0)/lambda));
    for (i=0;i<nx;i++){
      int ss=nx*j+i;
      
      ro[ss]=0.5*((ro_u+ro_l)+(ro_u-ro_l)*tanh((y[j]-s0)/lambda));
      vx[ss]=+vamp*tanh((y[j]-s0)/lambda);
      vy[ss]=dvy[i]*exp(-((y[j]-s0)*(y[j]-s0))/(4*lambda*lambda));
      vz[ss]=0.0;
      pr[ss]=pr0;
      
      if (angle == 90){
	bx[ss]=0.0;
	by[ss]=0.0;
	bz[ss]=b0;
      } else{
	bx[ss]=b0*cos(angle*dtor);
	by[ss]=0.0;
	bz[ss]=b0*sin(angle*dtor);
      }
      cx[ss]=bx[ss];
      cy[ss]=by[ss];

      // In 2D, cell center Bz is identical to cell edge Bz.
      // Thus cz is not explicitly initialized here.
      // They should be defined in constructer (see mhd2d_class.cpp).
      cnsvt(ss);
    }
  }

  // Boundary condition
  bound(val,nm,stxs,dnxs,stys,dnys);
} catch (...){
  mhd2d_io::abort_run("Exception while initializing KHI state or random generator.");
}
