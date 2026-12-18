#ifndef _COMMON_FUNC_H_
#define _COMMON_FUNC_H_

#include <random>

template <typename TYPE>
inline TYPE max(TYPE a, TYPE b)
{
  return( (a >= b)?a:b );
}

template <typename TYPE>
inline TYPE min(TYPE a, TYPE b)
{
  return( (a >= b)?b:a );
}

inline double minmod(double a, double b)
{
  return(+min(max(a,b),0.0)
	 +max(min(a,b),0.0));
}

inline double minmod3(double a, double b, double c)
{
  return(+min(max(max(a,b),c),0.0)
	 +max(min(min(a,b),c),0.0));
}

inline void rk_updt(double *f1, double f0, double df, double rkfac0, double rkfac1)
/* TVD Runge-Kutta update */
{
  (*f1)=rkfac0*f0+rkfac1*((*f1)+df);
}

double rand_noise(const double *params, unsigned seed); /* return uniform random distribution (params[0] +- paramas[1]) */
double rand_noise_mt(const double *params, std::mt19937 &engine); /* Mersenne Twister version with caller-owned state */

inline void cpy_array(double *a, const double *b, int n)
/* Copy n elements from b to a. The ranges must not overlap. */
{
#ifdef _OPENMP
#pragma omp simd
#endif
  for (int i=0;i<n;i++) a[i]=b[i];
}

void conv_d2f(float *valo, const double *vali, int n); /* convert double (vali) to single (valo) presicion */

void conv_f2d(double *valo, const float *vali, int n); /* convert single (vali) to double (valo) presicion */

void bc1d(double *f, int nx, int xoff, int dnx, int stx=0);
/* 1D boundary condition */
/* xoff = number of ghost cell */
// Set stx=1 for cell face quantity such as numerical flux
/* dn: 0 for periodic, -1 for Dirichlet, +1 for Neumann, -2 for zero-fix, +2 for open condition */

void bc2d(double *f, int nx, int ny, int xoff, int yoff,
	  int stx, int dnx, int sty, int dny);
/* 2D Boundary condition */
/* st: Flag for staggered grid. Set 1 when f is @ cell face (not center), else 0 */
/* dn: 0 for periodic, -1 for Dirichlet, +1 for Neumann, -2 for zero-fix, +2 for open condition */

void bc3d(double *f, int nx, int ny, int nz, int xoff, int yoff, int zoff,
	  int stx, int dnx, int sty, int dny, int stz, int dnz);
/* 3D Boundary condition */
/* st: Flag for staggered grid. Set 1 when f is @ cell face (not center), else 0 */
/* dn: 0 for periodic, -1 for Dirichlet, +1 for Neumann, -2 for zero-fix, +2 for open condition */

enum {
  BKUP_ERROR = -1,
  BKUP_NOT_FOUND = 0,
  BKUP_OK = 1
};

int bkup_load(double *p[], int nm, int nd, int *n, int *cnt,
              double *tim, double *dt, double *trec,
              int mpi_rank, const char *fildir);
int bkup_save(double *p[], int nm, int nd, int n, int cnt,
              double tim, double dt, double trec,
              int mpi_rank, const char *fildir);
/* Load and save backup data for restart */
/* Return BKUP_OK on success, BKUP_NOT_FOUND if no stamp exists, or BKUP_ERROR on failure */
/* p: Array of pointer for variables (ro,mx,my,...) */
/* nm: Number of variables (7 for MHD1D, 8 for multi-D MHD) */
/* nd: Number of spatial grid (nx*ny*nz) */
/* n,cnt: Numbers of iteration and output  */
/* tim,dt,trec: Simulation time, time step, and next time for output */
/* mpi_rank: # of MPI process. Set 0 for serial calc. */
/* fildir: data directory */

#endif
