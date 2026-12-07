#include "hmhd1d_class.hpp"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>

void HMHD1D::ideal(double dt)
{
  // 1D ideal MHD simulation
  // "Artificial" electron inertia effect incuded
  int i,ss,rk;
  static const double rk_fac[3][2]={{0.0,1.0},{0.5+(R_K-2)*0.25,0.5-(R_K-2)*0.25},{1./3.,2./3.}};
  const double dtdx=dt/dx;
  const auto func_flux=riemann[RMN];
  const auto func_lr=interpol[ODR-1];
  const auto func_df=df1[ODR-1];
  const std::size_t nx_size=static_cast<std::size_t>(nx);
  const std::size_t work_size=nm*nx_size;
  const std::size_t required_size=4*work_size+(de != 0 ? 2*nx_size : 0);
  static thread_local std::vector<double> work;
  if (work.size() != required_size) work.resize(required_size);
  double *ut=work.data();
  double *ul=ut+work_size;
  double *ur=ul+work_size;
  double *fx=ur+work_size;

  // B @ cell center
  cx=bx;
  cy=by;
  cz=bz;
  
  /* Copy current data */
  for (i=0;i<nm;i++){
    cpy_array(&ut[i*nx],val[i],nx);
  }

  /* Runge-kutta stage */
  for (rk=0;rk<R_K;rk++){
#ifdef _OPENMP
#pragma omp parallel private(i,ss)
#endif
    {
      /* Primitive variable at cell center */
#ifdef _OPENMP
#pragma omp for simd
#endif
      for (i=0;i<nx;i++){
	ss=i;
	prmtv(ss);
      }
      /* Primitive variable at cell face */
#ifdef _OPENMP
#pragma omp for
#endif
      for (i=2;i<nx-2;i++){
	ss=i;
	int sl=i+1,sr=i;
	double vl[7],vr[7];
	mhd_lrstate(&ro[ss],&vx[ss],&vy[ss],&vz[ss],&cy[ss],&cz[ss],&pr[ss],
		    cx[ss],gam,1,func_lr,vl,vr);
	/* Left-face @ i+1/2 */
	ul[nm*sl+0]=vl[0];	/* ro */
	ul[nm*sl+1]=vl[1];	/* vx */
	ul[nm*sl+2]=vl[2];	/* vy */
	ul[nm*sl+3]=vl[3];	/* vz */
	ul[nm*sl+4]=bx[sl];	// bx
	ul[nm*sl+5]=vl[4];	/* by */
	ul[nm*sl+6]=vl[5];	/* bz */
	ul[nm*sl+7]=vl[6];	/* pr */
	/* Right-face @ i-1/2 */
	ur[nm*sr+0]=vr[0];	/* ro */
	ur[nm*sr+1]=vr[1];	/* vx */
	ur[nm*sr+2]=vr[2];	/* vy */
	ur[nm*sr+3]=vr[3];	/* vz */
	ur[nm*sr+4]=bx[sr];	// bx
	ur[nm*sr+5]=vr[4];	/* by */
	ur[nm*sr+6]=vr[5];	/* bz */
	ur[nm*sr+7]=vr[6];	/* pr */
      }
      /* Numerical flux at cell face */
#ifdef _OPENMP
#pragma omp for
#endif
      for (i=3;i<nx-2;i++){
	ss=i;	
	double flux[8]={0},bn=0.5*(ul[nm*ss+4]+ur[nm*ss+4]);
	double dvsd[2]={(vx[i]-vx[i-1]),0.0};
	func_flux(ul[nm*ss+0],ul[nm*ss+1],ul[nm*ss+2],ul[nm*ss+3],ul[nm*ss+5],ul[nm*ss+6],ul[nm*ss+7],
		  ur[nm*ss+0],ur[nm*ss+1],ur[nm*ss+2],ur[nm*ss+3],ur[nm*ss+5],ur[nm*ss+6],ur[nm*ss+7],
		  bn,gam,dvsd,
		  &flux[0],&flux[1],&flux[2],&flux[3],&flux[5],&flux[6],&flux[7]);
	fx[nm*ss+0]=flux[0];	/* ro */
	fx[nm*ss+1]=flux[1];	/* mx */
	fx[nm*ss+2]=flux[2];	/* my */
	fx[nm*ss+3]=flux[3];	/* mz */
	fx[nm*ss+4]=0;		// bx
	fx[nm*ss+5]=flux[5];	/* by */
	fx[nm*ss+6]=flux[6];	/* bz */
	fx[nm*ss+7]=flux[7];	/* en */
      }

      // E-field correction by "artificial" electron inertia
      if (de != 0){
	crcte_pair(fx,fx+work_size);
      }

      /* Update */
#ifdef _OPENMP
#pragma omp for simd
#endif
      for (i=xoff;i<nx-xoff;i++){
	ss=i;
	double *val1[]={val[0]+ss,val[1]+ss,val[2]+ss,val[3]+ss,val[4]+ss,val[5]+ss,val[6]+ss,val[7]+ss};
	double val0[]={ut[0*nx+ss],ut[1*nx+ss],ut[2*nx+ss],ut[3*nx+ss],ut[4*nx+ss],ut[5*nx+ss],ut[6*nx+ss],ut[7*nx+ss]};
	mhd_updt1d(val1[0],val0[0],&fx[nm*ss+0],dtdx,rk_fac[rk],nm,func_df); // ro
	mhd_updt1d(val1[1],val0[1],&fx[nm*ss+1],dtdx,rk_fac[rk],nm,func_df); // mx
	mhd_updt1d(val1[2],val0[2],&fx[nm*ss+2],dtdx,rk_fac[rk],nm,func_df); // my
	mhd_updt1d(val1[3],val0[3],&fx[nm*ss+3],dtdx,rk_fac[rk],nm,func_df); // mz
	mhd_updt1d(val1[5],val0[5],&fx[nm*ss+5],dtdx,rk_fac[rk],nm,func_df); // by
	mhd_updt1d(val1[6],val0[6],&fx[nm*ss+6],dtdx,rk_fac[rk],nm,func_df); // bz
	mhd_updt1d(val1[7],val0[7],&fx[nm*ss+7],dtdx,rk_fac[rk],nm,func_df); // en
      }
      
    } // OpenMP
    // Boundary condition
    bound(val,nm,dnxs);
  }
}

void HMHD1D::hall_(double dt)
{
  // 1D Hall term simulation
  // "Artificial" electron inertia effect incuded
  int i,ss,rk;
  static const double rk_fac[3][2]={{0.0,1.0},{0.5+(R_K-2)*0.25,0.5-(R_K-2)*0.25},{1./3.,2./3.}};
  const double dtdx=dt/dx;
  constexpr double alpha=std::clamp<double>(HDCOEF,0.0,1.0); // Hyper diffusion coef.
  const auto func_flux=&calc_flux_hall_lf;
  const auto func_lr=interpol[ODR-1];
  const auto func_df=df1[ODR-1];
  // hy ~ (dBz/dx)/rho and hz ~ -(dBy/dx)/rho: reflection parity is -p_B*p_rho.
  const auto hall_bc=[this](int b_bc, int velocity_bc){
    if (b_bc == 0 && dnxs[0] == 0) return 0;
    if (std::abs(b_bc) == 1 && std::abs(dnxs[0]) == 1) return -b_bc*dnxs[0];
    return velocity_bc; // Keep the prescribed velocity BC for other boundary types.
  };
  const int hall_dnxs[]={dnxs[1],hall_bc(dnxs[6],dnxs[2]),hall_bc(dnxs[5],dnxs[3])};
  const std::size_t nx_size=static_cast<std::size_t>(nx);
  const std::size_t work_size=nm*nx_size;
  const std::size_t required_size=4*work_size+(de != 0 ? 2*nx_size : 0);
  static thread_local std::vector<double> work;
  if (work.size() != required_size) work.resize(required_size);
  double *ut=work.data();
  double *ul=ut+work_size;
  double *ur=ul+work_size;
  double *fx=ur+work_size;

  // B @ cell center
  cx=bx;
  cy=by;
  cz=bz;
  
  /* Copy current data */
  for (i=0;i<nm;i++){
    cpy_array(&ut[i*nx],val[i],nx);
  }

  /* Runge-kutta stage */
  for (rk=0;rk<R_K;rk++){
#ifdef _OPENMP
#pragma omp parallel private(i,ss)
#endif
    {
      /* Hall velocity at cell center */
#ifdef _OPENMP
#pragma omp for simd
#endif
      for (i=xoff;i<nx-xoff;i++){
	ss=i;
	hallv(ss);
      }
#ifdef _OPENMP
#pragma omp single
#endif
      {
	double *pv[3]={hx,hy,hz};
	bound(pv,3,hall_dnxs);
      }
      /* Primitive variable at cell face */
#ifdef _OPENMP
#pragma omp for
#endif
      for (i=2;i<nx-2;i++){
	ss=i;
	int sl=i+1,sr=i;
	double vl[7],vr[7];
	mhd_lr_single(&ro[ss],1,func_lr,&vl[0],&vr[0]);
	mhd_lr_single(&hx[ss],1,func_lr,&vl[1],&vr[1]);
	mhd_lr_single(&hy[ss],1,func_lr,&vl[2],&vr[2]);
	mhd_lr_single(&hz[ss],1,func_lr,&vl[3],&vr[3]);
	mhd_lr_single(&cy[ss],1,func_lr,&vl[4],&vr[4]);
	mhd_lr_single(&cz[ss],1,func_lr,&vl[5],&vr[5]);
	mhd_lr_single(&en[ss],1,func_lr,&vl[6],&vr[6]);
	/* Left-face @ i+1/2 */
	ul[nm*sl+0]=vl[0];	/* ro */
	ul[nm*sl+1]=vl[1];	/* hx */
	ul[nm*sl+2]=vl[2];	/* hy */
	ul[nm*sl+3]=vl[3];	/* hz */
	ul[nm*sl+4]=bx[sl];	// bx
	ul[nm*sl+5]=vl[4];	/* by */
	ul[nm*sl+6]=vl[5];	/* bz */
	ul[nm*sl+7]=vl[6];	/* en */
	/* Right-face @ i-1/2 */
	ur[nm*sr+0]=vr[0];	/* ro */
	ur[nm*sr+1]=vr[1];	/* hx */
	ur[nm*sr+2]=vr[2];	/* hy */
	ur[nm*sr+3]=vr[3];	/* hz */
	ur[nm*sr+4]=bx[sr];	// bx
	ur[nm*sr+5]=vr[4];	/* by */
	ur[nm*sr+6]=vr[5];	/* bz */
	ur[nm*sr+7]=vr[6];	/* en */
      }
      /* Numerical flux at cell face */
#ifdef _OPENMP
#pragma omp for
#endif
      for (i=3;i<nx-2;i++){
	ss=i;	
	double flux[8]={0},bn=0.5*(ul[nm*ss+4]+ur[nm*ss+4]);
	// double rn=min(ul[nm*ss+0],ur[nm*ss+0]);
	double rn=min(ro[ss-1],ro[ss]); // Conservative estimate
	double smax=0.0;
	smax+=max(std::fabs(ul[nm*ss+1]),std::fabs(ur[nm*ss+1])); // Hall velocity
	smax+=vphix*std::fabs(bn/rn); // Whistler velocity
	func_flux(ul[nm*ss+0],ul[nm*ss+1],ul[nm*ss+2],ul[nm*ss+3],ul[nm*ss+5],ul[nm*ss+6],ul[nm*ss+7],
		  ur[nm*ss+0],ur[nm*ss+1],ur[nm*ss+2],ur[nm*ss+3],ur[nm*ss+5],ur[nm*ss+6],ur[nm*ss+7],
		  bn,smax,
		  &flux[5],&flux[6],&flux[7]);
	fx[nm*ss+0]=flux[0];	/* ro */
	fx[nm*ss+1]=flux[1];	/* mx */
	fx[nm*ss+2]=flux[2];	/* my */
	fx[nm*ss+3]=flux[3];	/* mz */
	fx[nm*ss+4]=0;		// bx
	fx[nm*ss+5]=flux[5];	/* by */
	fx[nm*ss+6]=flux[6];	/* bz */
	fx[nm*ss+7]=flux[7];	/* en */

	if constexpr (alpha > 0.0){
	  // Hyper diffusion
	  const double by_face=0.5*(cy[ss-1]+cy[ss]);
	  const double bz_face=0.5*(cz[ss-1]+cz[ss]);
	  const double scale=0.125*alpha*smax;
	  double df[2]={0};
	  df[0]=scale*(cy[ss+1]-3.0*(cy[ss]-cy[ss-1])-cy[ss-2]);
	  df[1]=scale*(cz[ss+1]-3.0*(cz[ss]-cz[ss-1])-cz[ss-2]);
	  fx[nm*ss+5]+=df[0];
	  fx[nm*ss+6]+=df[1];
	  fx[nm*ss+7]+=df[0]*by_face;
	  fx[nm*ss+7]+=df[1]*bz_face;
	}
      }

      // E-field correction by "artificial" electron inertia
      if (de != 0){
	crcte_pair(fx,fx+work_size);
      }
      
      /* Update */
#ifdef _OPENMP
#pragma omp for simd
#endif
      for (i=xoff;i<nx-xoff;i++){
	ss=i;
	double *val1[]={val[0]+ss,val[1]+ss,val[2]+ss,val[3]+ss,val[4]+ss,val[5]+ss,val[6]+ss,val[7]+ss};
	double val0[]={ut[0*nx+ss],ut[1*nx+ss],ut[2*nx+ss],ut[3*nx+ss],ut[4*nx+ss],ut[5*nx+ss],ut[6*nx+ss],ut[7*nx+ss]};
	// mhd_updt1d(val1[0],val0[0],&fx[nm*ss+0],dtdx,rk_fac[rk],nm,func_df); // ro
	// mhd_updt1d(val1[1],val0[1],&fx[nm*ss+1],dtdx,rk_fac[rk],nm,func_df); // mx
	// mhd_updt1d(val1[2],val0[2],&fx[nm*ss+2],dtdx,rk_fac[rk],nm,func_df); // my
	// mhd_updt1d(val1[3],val0[3],&fx[nm*ss+3],dtdx,rk_fac[rk],nm,func_df); // mz
	mhd_updt1d(val1[5],val0[5],&fx[nm*ss+5],dtdx,rk_fac[rk],nm,func_df); // by
	mhd_updt1d(val1[6],val0[6],&fx[nm*ss+6],dtdx,rk_fac[rk],nm,func_df); // bz
	mhd_updt1d(val1[7],val0[7],&fx[nm*ss+7],dtdx,rk_fac[rk],nm,func_df); // en
      }
      
    } // OpenMP
    // Boundary condition
    bound(val,nm,dnxs);
  }
}

void HMHD1D::crcte_pair(double *fx, double *delta)
{
  double *delta_fby=delta;
  double *delta_fbz=delta+nx;
#ifdef _OPENMP
#pragma omp sections
#endif
  {
#ifdef _OPENMP
#pragma omp section
#endif
    {
      crcte(&fx[5],delta_fby,nm,ro,dnxs[1]*dnxs[5]);
    }
#ifdef _OPENMP
#pragma omp section
#endif
    {
      crcte(&fx[6],delta_fbz,nm,ro,dnxs[1]*dnxs[6]);
    }
  }

  // Both corrections are ready. Accumulate them in the original order at each face.
#ifdef _OPENMP
#pragma omp for
#endif
  for (int i=1;i<nx;i++){
    const double by_face=0.5*(cy[i-1]+cy[i]);
    const double bz_face=0.5*(cz[i-1]+cz[i]);
    fx[nm*i+7]+=delta_fby[i]*by_face;
    fx[nm*i+7]+=delta_fbz[i]*bz_face;
  }
}

// [IMPORTANT] Following functions relate electric field Enew and its base value Eorg
// Their relation is (ro-de^2 \nabla^2) Enew = ro*Eorg
// ro: number density (normalized by ro0)
// de: electron inertia length in density of ro0
// Eorg: electric field WITHOUT the electron inertia effect
// Enew: electric field WITH the electron inertia effect
// Reference: Amano, 2015, JCP

void HMHD1D::crcte(double *fbt, double *delta_fbt, int nm, const double *ro, int dnx)
// Correct cell-face electric field by electron inertia
// fbt = Flux for B(y,z) (= -ez or +ey)
// delta_fbt = Corrected flux minus original flux at each face
// ro  = density at cell center
{
  int i,ss;
  const std::size_t nx_size=static_cast<std::size_t>(nx);
  const std::size_t required_size=4*nx_size;
  static thread_local std::vector<double> work;
  if (work.size() != required_size) work.resize(required_size);
  double *etmp=work.data();
  double *dummy=etmp+2*nx_size;
  double *ro_face=etmp+3*nx_size;
  for (i=0;i<nx;i++){
    ss=i;
    etmp[0*nx+ss]=etmp[1*nx+ss]=fbt[nm*ss];
    dummy[ss]=1.0;
  }
  for (i=1;i<nx;i++){
    ss=i;
    ro_face[ss]=0.5*(ro[ss-1]+ro[ss]);
  }
  // eorg2enew(&etmp[0*nx],&etmp[1*nx],ro_face,dnx);
  eorg2enew(&etmp[0*nx],&etmp[1*nx],dummy,dnx);
  for (i=1;i<nx;i++){
    ss=i;
    // The filter has applied boundary conditions to its copy of the input.
    delta_fbt[ss]=etmp[nx+ss]-fbt[nm*ss];
    fbt[nm*ss]=etmp[nx+ss];
  }
}

namespace {

int cg_failure(int iteration, const char *reason)
{
  std::fprintf(stderr,"Hall electric-field CG failed at iteration %d: %s\n",iteration,reason);
  return 0;
}

void bound_electric_face(double *f, int nx, int xoff, int dnx)
{
  // Set boundary condition for cell-face electric fleid
  if (dnx == -1){
    // An odd field vanishes on the two physical boundary faces.
    f[xoff]=0.0;
    f[nx-xoff]=0.0;
  } else if (dnx != 0 && dnx != 1){
    std::fprintf(stderr,"Unsupported Hall electric-field boundary flag %d\n",dnx);
    std::exit(EXIT_FAILURE);
  }
  bc1d(f,nx,xoff,dnx,1);
}

}

void HMHD1D::enew2eorg(double *enew, double *eorg, const double *ro, int dnx)
/* Convert Enew => Eorg at cell faces */
/* ro is number density and de is electron inertia length (both are normalized) */
// ro should be defined at cell face (not center)
/* Boundary condition included */
{
  const double fac=(de*de)/(dx*dx);
  const auto func_d2f=df2[ODR-1];

  /* Boundary condition for Enew */
  bound_electric_face(enew,nx,xoff,dnx);

  for (int i=xoff;i<=nx-xoff;i++){
    int ss=i;
    eorg[ss]=enew[ss]-fac*func_d2f(&enew[ss])/ro[ss];
  }
  
  /* Boundary condition for Eorg (output) */
  bound_electric_face(eorg,nx,xoff,dnx);
}

void HMHD1D::eorg2enew(double *eorg, double *enew, const double *ro, int dnx)
/* Wrapper of emhd_eorg2enew functions */
{
  int cnt;
  cnt=eorg2enew_cg(eorg,enew,ro,dnx);
  if (!cnt) std::exit(EXIT_FAILURE);
}

int HMHD1D::eorg2enew_cg(double *eorg, double *enew, const double *ro, int dnx)
/* Convert Eorg => Enew at cell faces with Conjugate Gradient method */
/* ro is number density and de is electron inertia length (both are normalized) */
// ro should be defined at cell face (not center)
/* Boundary condition included */
{
  int i,ss;
  int cnt=0;
  const int cmax=nx;
  const double eps=1e-8;
  const double fac=(de*de)/(dx*dx);
  double numer,denom,coef,anorm,anormf=0.0;
  const std::size_t nx_size=static_cast<std::size_t>(nx);
  const std::size_t required_size=3*nx_size;
  static thread_local std::vector<double> work;
  if (work.size() != required_size) work.resize(required_size);
  double *rk=work.data();
  double *pk=rk+nx_size;
  double *ap=pk+nx_size;
  const auto func_d2f=df2[ODR-1];
  const int left=xoff, right=nx-xoff;
  const int first=(dnx == -1) ? left+1 : left;
  const int last=(dnx == -1) ? right-1 : right;
  // Half weights count one periodic face and symmetrize the Neumann stencil.
  const auto weight=[left,right](int i){
    return (i == left || i == right) ? 0.5 : 1.0;
  };

  /* Initialize */
  bound_electric_face(eorg,nx,xoff,dnx); /* Boundary condition for Eorg */
  bound_electric_face(enew,nx,xoff,dnx); /* Boundary condition for Enew */
  numer=0.0;
  for (i=first;i<=last;i++){
    ss=i;
    rk[ss]=ro[ss]*eorg[ss]-(ro[ss]*enew[ss]-fac*func_d2f(&enew[ss]));
    pk[ss]=rk[ss];
    numer+=weight(i)*rk[ss]*rk[ss];
    anormf+=weight(i)*std::fabs(rk[ss]);
  }

  if (!std::isfinite(anormf) || !std::isfinite(numer)) return cg_failure(0,"nonfinite initial residual");
  if (anormf == 0.0) return cmax;

  /* Iteration */
  do{

    bound_electric_face(pk,nx,xoff,dnx); /* Boundary condition for Pk */
    denom=0.0;
    for (i=first;i<=last;i++){
      ss=i;
      ap[ss]=(ro[ss]*pk[ss]-fac*func_d2f(&pk[ss]));
      denom+=weight(i)*pk[ss]*ap[ss];
    }
    if (!std::isfinite(denom) || denom <= 0.0) return cg_failure(cnt+1,"nonpositive or nonfinite p.Ap");
    coef=numer/denom;
    if (!std::isfinite(coef) || coef <= 0.0) return cg_failure(cnt+1,"nonpositive or nonfinite alpha");

    anorm=0.0;
    for (i=first;i<=last;i++){
      ss=i;
      enew[ss]+=coef*pk[ss];
      if (!std::isfinite(enew[ss])) return cg_failure(cnt+1,"nonfinite electric field");
      rk[ss]-=coef*ap[ss];
      anorm+=weight(i)*std::fabs(rk[ss]);
    }
    
    denom=numer;
    numer=0.0;
    for (i=first;i<=last;i++){
      ss=i;
      numer+=weight(i)*rk[ss]*rk[ss];
    }
    if (!std::isfinite(anorm) || !std::isfinite(numer)) return cg_failure(cnt+1,"nonfinite residual");
    coef=numer/denom;
    if (!std::isfinite(coef) || (coef == 0.0 && anorm > eps*anormf)) return cg_failure(cnt+1,"invalid beta");

    for (i=first;i<=last;i++){
      ss=i;
      pk[ss]=rk[ss]+coef*pk[ss];
    }
    
  } while( (anorm > eps*anormf) && (++cnt < cmax) );

  if (cnt == cmax) return cg_failure(cnt,"iteration limit reached");

  /* Boundary condition for Enew (output) */
  bound_electric_face(enew,nx,xoff,dnx);

  return cmax-cnt;		/* If zero, iteration does NOT converge */
}
