#include "hmhd1d_class.hpp"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>

void HMHD1D::hall_(double dt)
{
  // 1D Hall term simulation
  // "Artificial" electron inertia effect incuded
  int i,rk;
  static const double rk_fac[3][2]={{0.0,1.0},{0.5+(R_K-2)*0.25,0.5-(R_K-2)*0.25},{1./3.,2./3.}};
  const double dtdx=dt/dx;
  const double idx=1.0/dx;
  const double vphix=whistler_factor(idx);
  constexpr double alpha=std::clamp<double>(HDCOEF,0.0,1.0); // Hyper diffusion coef.
  const auto func_flux=&calc_flux_hall_lf;
  constexpr auto func_lr=(HALLP)?l_interp[ODR-1]:interpol[ODR-1];
  constexpr auto func_df=df1[ODR-1];
  // hy ~ (dBz/dx)/rho and hz ~ -(dBy/dx)/rho: reflection parity is -p_B*p_rho.
  const auto hall_bc=[this](int b_bc, int velocity_bc){
    if (b_bc == 0 && dnxs[0] == 0) return 0;
    if (std::abs(b_bc) == 1 && std::abs(dnxs[0]) == 1) return -b_bc*dnxs[0];
    return velocity_bc; // Keep the prescribed velocity BC for other boundary types.
  };
  const int hall_dnxs[]={dnxs[1],hall_bc(dnxs[6],dnxs[2]),hall_bc(dnxs[5],dnxs[3])};
  const std::size_t nx_size=static_cast<std::size_t>(nx);
  const std::size_t work_size=nm*nx_size;
  const std::size_t old_size=(HALLP ? 2 : 3)*nx_size; // By, Bz and optionally energy
  const std::size_t required_size=old_size+3*work_size;
  static thread_local std::vector<double> work;
  if (work.size() != required_size) work.resize(required_size);
  double *ut=work.data();
  double *ul=ut+old_size;
  double *ur=ul+work_size;
  double *fx=ur+work_size;

  // B @ cell center
  cx=bx;
  cy=by;
  cz=bz;
  
#ifdef _OPENMP
#pragma omp simd
#endif
  for (i=0;i<nx;i++){
    ut[i]=by[i];
    ut[nx+i]=bz[i];
    if constexpr (!HALLP) ut[2*nx+i]=en[i];
  }

  /* Runge-kutta stage */
  for (rk=0;rk<R_K;rk++){
#ifdef _OPENMP
#pragma omp parallel private(i)
#endif
    {
      // Save the substep's initial pressure and velocity. hallv() does not use them.
      if (rk == 0){
#ifdef _OPENMP
#pragma omp for simd nowait
#endif
        for (i=xoff;i<nx-xoff;i++) prmtv(i);
      }
      /* Hall velocity at cell center */
#ifdef _OPENMP
#pragma omp for simd
#endif
      for (i=xoff;i<nx-xoff;i++) hallv(i,idx);
#ifdef _OPENMP
#pragma omp single
#endif
      {
	double *pv[3]={hx,hy,hz};
	bound(pv,3,hall_dnxs);
      }
      /* Primitive variable at cell face */
#ifdef _OPENMP
#pragma omp for simd
#endif
      for (i=2;i<nx-2;i++){
	const int ss=i;
	int sl=i+1,sr=i;
	double vl[7]={ro[ss],hx[ss],hy[ss],hz[ss],cy[ss],cz[ss],en[ss]};
	double vr[7]={ro[ss],hx[ss],hy[ss],hz[ss],cy[ss],cz[ss],en[ss]};
	// mhd_lr_single(&ro[ss],1,func_lr,&vl[0],&vr[0]);
	mhd_lr_single(&hx[ss],1,func_lr,&vl[1],&vr[1]);
	mhd_lr_single(&hy[ss],1,func_lr,&vl[2],&vr[2]);
	mhd_lr_single(&hz[ss],1,func_lr,&vl[3],&vr[3]);
	mhd_lr_single(&cy[ss],1,func_lr,&vl[4],&vr[4]);
	mhd_lr_single(&cz[ss],1,func_lr,&vl[5],&vr[5]);
	// mhd_lr_single(&en[ss],1,func_lr,&vl[6],&vr[6]);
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
#pragma omp for simd
#endif
      for (i=3;i<nx-2;i++){
	const int ss=i;
	double flux[8]={0},bn=0.5*(ul[nm*ss+4]+ur[nm*ss+4]);
	// double rn=min(ul[nm*ss+0],ur[nm*ss+0]);
	double rn=min(ro[ss-1],ro[ss]); // Conservative estimate
	double smax=0.0;
	smax+=max(std::fabs(ul[nm*ss+1]),std::fabs(ur[nm*ss+1])); // Hall velocity
	smax+=vphix*std::fabs(bn/rn); // Whistler velocity
	func_flux(ul[nm*ss+0],ul[nm*ss+1],ul[nm*ss+2],ul[nm*ss+3],ul[nm*ss+5],ul[nm*ss+6],ul[nm*ss+7],
		  ur[nm*ss+0],ur[nm*ss+1],ur[nm*ss+2],ur[nm*ss+3],ur[nm*ss+5],ur[nm*ss+6],ur[nm*ss+7],
		  bn,(HALLP)?0:smax,
		  &flux[5],&flux[6],&flux[7]);
	// fx[nm*ss+0]=flux[0];	/* ro */
	// fx[nm*ss+1]=flux[1];	/* mx */
	// fx[nm*ss+2]=flux[2];	/* my */
	// fx[nm*ss+3]=flux[3];	/* mz */
	// fx[nm*ss+4]=0;		// bx
	fx[nm*ss+5]=flux[5];	/* by */
	fx[nm*ss+6]=flux[6];	/* bz */
	fx[nm*ss+7]=flux[7];	/* en */

	if constexpr (alpha > 0.0){
	  // Hyper diffusion
	  const double scale=0.125*alpha*smax;
	  double df[2]={0};
	  df[0]=scale*(cy[ss+1]-3.0*(cy[ss]-cy[ss-1])-cy[ss-2]);
	  df[1]=scale*(cz[ss+1]-3.0*(cz[ss]-cz[ss-1])-cz[ss-2]);
	  fx[nm*ss+5]+=df[0];
	  fx[nm*ss+6]+=df[1];
	  if constexpr (!HALLP){
	    fx[nm*ss+7]+=df[0]*(0.5*(cy[ss-1]+cy[ss]));
	    fx[nm*ss+7]+=df[1]*(0.5*(cz[ss-1]+cz[ss]));
	  }
	}
      }

      // E-field correction by "artificial" electron inertia
      // Reuse the left states as scratch only when correcting the energy flux.
      crcte_pair(fx,HALLP ? nullptr : ul);
      
      /* Update */
#ifdef _OPENMP
#pragma omp for simd
#endif
      for (i=xoff;i<nx-xoff;i++){
	const int ss=i;
	mhd_updt1d(by+ss,ut[ss],&fx[nm*ss+5],dtdx,rk_fac[rk],nm,func_df);
	mhd_updt1d(bz+ss,ut[nx+ss],&fx[nm*ss+6],dtdx,rk_fac[rk],nm,func_df);
	if constexpr (!HALLP){
	  mhd_updt1d(en+ss,ut[2*nx+ss],&fx[nm*ss+7],dtdx,rk_fac[rk],nm,func_df);
	}
      }
      // Restore the substep's initial pressure after the final magnetic update, before filling ghosts.
      if (rk == R_K-1){
#ifdef _OPENMP
#pragma omp for simd nowait
#endif
        for (i=xoff;i<nx-xoff;i++){
          if (HALLP || mhd_ieos(ro[i],vx[i],vy[i],vz[i],cx[i],cy[i],cz[i],en[i],gam) <= 0.0){
            en[i]=mhd_energy(ro[i],vx[i],vy[i],vz[i],cx[i],cy[i],cz[i],pr[i],gam);
          }
        }
      }
      
    } // OpenMP
    // Boundary condition
    bound(val,nm,dnxs);
  }
}

void HMHD1D::hall_flux(double *fx, double *work, double vphix)
{
  // Face i lies between cells i-1 and i. Reuse four nx-sized blocks of ur.
  double *fen=work;
  double *a=fen+nx;
  double *qy=a+nx;
  double *qz=qy+nx;
  const double idx=1.0/dx;
  constexpr double alpha=std::clamp<double>(HDCOEF,0.0,1.0);
  constexpr auto func_df=df1[ODR-1];
  constexpr int extra=(ODR >= 3) ? 1 : 0;
  constexpr auto func_hd=[](const double *f){
    if constexpr (ODR <= 2) return cal_d2f_2nd(f);
    return 0.5*(cal_d2f_2nd(f)+cal_d2f_4th(f));
  };

  // Face Hall coefficient a and cell-centered q = kappa C B.
#ifdef _OPENMP
#pragma omp for simd
#endif
  for (int i=xoff-1-extra;i<=nx-xoff+extra;i++){
    const double r2=cal_fcen_2nd(ro+i-1);
    const double r4=cal_fcen_4th(ro+i-1);
    const double rn=(ODR <= 2 || r4 <= 0.5*std::min(ro[i-1],ro[i])) ? r2 : r4;
    a[i]=idx*di*bx[i]/rn;
    if constexpr (alpha > 0.0){
      const double k=0.125*alpha*vphix*std::fabs(cx[i]/ro[i]);
      qy[i]=k*func_hd(cy+i);
      qz[i]=k*func_hd(cz+i);
    }
  }

  // Add -Ez and +Ey using the same staggered differences as halls().
  const auto cell_a=[&](int i){ return idx*di*cx[i]/ro[i]; };
#ifdef _OPENMP
#pragma omp for simd nowait
#endif
  for (int i=xoff-extra;i<=nx-xoff+extra;i++){
    double fy,fz;
    if constexpr (ODR == 2){
      const double al=cell_a(i-1),ar=cell_a(i);
      fy=-(16.0*a[i]*(cz[i]-cz[i-1])-al*(cz[i]-cz[i-2])-ar*(cz[i+1]-cz[i-1]))/12.0;
      fz=+(16.0*a[i]*(cy[i]-cy[i-1])-al*(cy[i]-cy[i-2])-ar*(cy[i+1]-cy[i-1]))/12.0;
    } else{
      fy=-a[i]*func_df(cz+i-1);
      fz=+a[i]*func_df(cy+i-1);
    }
    if constexpr (alpha > 0.0){
      fy+=qy[i]-qy[i-1];
      fz+=qz[i]-qz[i-1];
    }
    fx[nm*i+5]+=fy;
    fx[nm*i+6]+=fz;
  }

  // Antisymmetric energy transfer between cells i and j. L = -G^T a G
  // for the staggered gradient G, or the compact stencil for ODR=2.
  // The q terms leave kappa |C B|^2 / dx as heat without updating p.
  const auto transfer=[&](int i, int r){
    const int j=i+r;
    double l,c=0.0;
    if constexpr (ODR == 1){
      l=a[j];
      c=1.0;
    } else if constexpr (ODR == 2){
      l=(r == 1) ? (4.0/3.0)*a[j] : -cell_a(i+1)/12.0;
      c=(r == 1) ? 1.0 : 0.0;
    } else if (r == 1){
      l=(27.0*(a[i]+a[i+2])+729.0*a[i+1])/576.0;
      c=28.0/24.0;
    } else if (r == 2){
      l=-27.0*(a[i+1]+a[i+2])/576.0;
      c=-1.0/24.0;
    } else{
      l=a[i+2]/576.0;
    }
    double flux=l*(cz[i]*cy[j]-cy[i]*cz[j]);
    if constexpr (alpha > 0.0){
      if (c != 0.0) flux+=c*(cy[i]*qy[j]-cy[j]*qy[i]+cz[i]*qz[j]-cz[j]*qz[i]);
    }
    return flux;
  };

  // Sum all cell pairs crossing each face, counting a distance-r pair on r faces.
#ifdef _OPENMP
#pragma omp for simd
#endif
  for (int i=xoff;i<=nx-xoff;i++){
    fen[i]=transfer(i-1,1);
    if constexpr (ODR >= 2) fen[i]+=transfer(i-2,2)+transfer(i-1,2);
    if constexpr (ODR >= 3) fen[i]+=transfer(i-3,3)+transfer(i-2,3)+transfer(i-1,3);
  }
}

void HMHD1D::halls(double dt)
{
  // Skew-symmetric Hall update with gas heating by hyperdiffusion
  int i,rk;
  static constexpr double rk_fac[3][2]={{0.0,1.0},{0.75,0.25},{1./3.,2./3.}};
  static constexpr double heat_weight[3]={1./6.,1./6.,2./3.};
  const double dtdx=dt/dx;
  const double idx=1.0/dx;
  const double vphix=whistler_factor(idx);
  constexpr double alpha=std::clamp<double>(HDCOEF,0.0,1.0); // Hyper diffusion coef.
  constexpr auto func_bc=fcen[ODR-1];
  constexpr auto func_df=df1[ODR-1]; // Same flux difference as ideal MHD
  // Match the curvature to func_df applied to a two-cell flux difference.
  constexpr auto func_hd=[](const double *f){
    if constexpr (ODR <= 2) return cal_d2f_2nd(f);
    return 0.5*(cal_d2f_2nd(f)+cal_d2f_4th(f));
  };
  constexpr int extra=(ODR >= 3) ? 1 : 0; // Extra face on each side for cal_df_4th
  const std::size_t nx_size=static_cast<std::size_t>(nx);
  const std::size_t old_size=2*nx_size; // By, Bz
  const std::size_t required_size=old_size+nm*nx_size;
  static thread_local std::vector<double> work;
  if (work.size() != required_size) work.resize(required_size);
  double *ut=work.data();
  double *fx=ut+old_size;
  double *heat=fx+7; // Reuse the energy flux slot for each right cell's RK3 sum.

  // B @ cell center
  cx=bx;
  cy=by;
  cz=bz;

#ifdef _OPENMP
#pragma omp simd
#endif
  for (i=0;i<nx;i++){
    ut[i]=by[i];
    ut[nx+i]=bz[i];
  }

  /* >=3rd-order Runge-Kutta is required for stable calculation of Hall term  */
  for (rk=0;rk<3;rk++){
#ifdef _OPENMP
#pragma omp parallel private(i)
#endif
    {
      // Save the substep's initial pressure and velocity.
      if (rk == 0){
#ifdef _OPENMP
#pragma omp for simd nowait
#endif
        for (i=xoff;i<nx-xoff;i++) prmtv(i);
      }

      /* Numerical flux at cell face i-1/2 */
#ifdef _OPENMP
#pragma omp for simd
#endif
      for (i=xoff-extra;i<=nx-xoff+extra;i++){
        const int ss=i;
        double rn=func_bc(ro+ss-1);
	if constexpr (ODR >= 3){
	  const double rp=0.5*(ro[ss-1]+ro[ss]);
	  rn=(rn <= 0.5*std::min(ro[ss-1],ro[ss]))?rp:rn;
	}
        const double fac=di*bx[ss]/rn;

        if constexpr (ODR == 2){
          // Compact fourth order: the two-face difference gives (4 L(dx) - L(2dx))/3.
          // The wide differences use cell-centered coefficients for self-adjointness.
          const double al=di*cx[ss-1]/ro[ss-1];
          const double ar=di*cx[ss]/ro[ss];
          fx[nm*ss+5]=-(idx/12.0)*(16.0*fac*(cz[ss]-cz[ss-1])
                                    -al*(cz[ss]-cz[ss-2])-ar*(cz[ss+1]-cz[ss-1]));
          fx[nm*ss+6]=+(idx/12.0)*(16.0*fac*(cy[ss]-cy[ss-1])
                                    -al*(cy[ss]-cy[ss-2])-ar*(cy[ss+1]-cy[ss-1]));
        } else{
          // Paired staggered differences: second order for ODR=1, fourth for ODR>=3.
          const double dby=func_df(cy+ss-1)*idx;
          const double dbz=func_df(cz+ss-1)*idx;
          fx[nm*ss+5]=-fac*dbz; // -Ez
          fx[nm*ss+6]=+fac*dby; // +Ey
        }

        if constexpr (alpha > 0.0){
          const double kl=0.125*alpha*vphix*std::fabs(cx[ss-1]/ro[ss-1]);
          const double kr=0.125*alpha*vphix*std::fabs(cx[ss]/ro[ss]);
          const double d2y=func_hd(cy+ss),d2z=func_hd(cz+ss);
          fx[nm*ss+5]+=kr*d2y-kl*func_hd(cy+ss-1);
          fx[nm*ss+6]+=kr*d2z-kl*func_hd(cz+ss-1);

          // Only the dissipated energy heats the gas. Apply dt/dx after stage 3.
          heat[nm*ss]=(rk == 0 ? 0.0 : heat[nm*ss])+heat_weight[rk]*kr*(d2y*d2y+d2z*d2z);
        }
      }

      // E-field correction by "artificial" electron inertia
      crcte_pair(fx,nullptr);

      /* Update */
#ifdef _OPENMP
#pragma omp for simd
#endif
      for (i=xoff;i<nx-xoff;i++){
        const int ss=i;
        mhd_updt1d(by+ss,ut[ss],&fx[nm*ss+5],dtdx,rk_fac[rk],nm,func_df);
        mhd_updt1d(bz+ss,ut[nx+ss],&fx[nm*ss+6],dtdx,rk_fac[rk],nm,func_df);
      }
      // Reconstruct total energy with the final B and the heated gas pressure.
      if (rk == 2){
#ifdef _OPENMP
#pragma omp for simd nowait
#endif
        for (i=xoff;i<nx-xoff;i++){
          if constexpr (alpha > 0.0) pr[i]+=(gam-1.0)*dtdx*heat[nm*i];
          en[i]=mhd_energy(ro[i],vx[i],vy[i],vz[i],cx[i],cy[i],cz[i],pr[i],gam);
        }
      }
    } // OpenMP
    // Boundary condition
    bound(val,nm,dnxs);
  }
}

void HMHD1D::crcte_pair(double *fx, double *delta)
{
  if (de == 0.0) return;

  double *delta_fby=delta;
  double *delta_fbz=delta ? delta+nx : nullptr;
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

  if (!delta) return; // No total energy flux to correct in this Hall step.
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
  const std::size_t nx_size=static_cast<std::size_t>(nx);
  const std::size_t required_size=4*nx_size;
  static thread_local std::vector<double> work;
  if (work.size() != required_size) work.resize(required_size);
  double *etmp=work.data();
  double *dummy=etmp+2*nx_size;
  double *ro_face=etmp+3*nx_size;
#ifdef _OPENMP
#pragma omp simd
#endif
  for (int i=0;i<nx;i++){
    etmp[i]=etmp[nx+i]=fbt[nm*i];
    dummy[i]=1.0;
  }
  // for (int i=1;i<nx;i++) ro_face[i]=0.5*(ro[i-1]+ro[i]);
  // eorg2enew(&etmp[0*nx],&etmp[1*nx],ro_face,dnx);
  eorg2enew(&etmp[0*nx],&etmp[1*nx],dummy,dnx);
  // Compute the correction against the original flux before overwriting it.
  if (delta_fbt){
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int i=1;i<nx;i++) delta_fbt[i]=etmp[nx+i]-fbt[nm*i];
  }
#ifdef _OPENMP
#pragma omp simd
#endif
  for (int i=1;i<nx;i++) fbt[nm*i]=etmp[nx+i];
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
  constexpr auto func_d2f=df2[ODR-1];

  /* Boundary condition for Enew */
  bound_electric_face(enew,nx,xoff,dnx);

#ifdef _OPENMP
#pragma omp simd
#endif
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
  constexpr auto func_d2f=df2[ODR-1];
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
#ifdef _OPENMP
#pragma omp simd private(ss) reduction(+:denom)
#endif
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
#ifdef _OPENMP
#pragma omp simd private(ss) reduction(+:numer)
#endif
    for (i=first;i<=last;i++){
      ss=i;
      numer+=weight(i)*rk[ss]*rk[ss];
    }
    if (!std::isfinite(anorm) || !std::isfinite(numer)) return cg_failure(cnt+1,"nonfinite residual");
    coef=numer/denom;
    if (!std::isfinite(coef) || (coef == 0.0 && anorm > eps*anormf)) return cg_failure(cnt+1,"invalid beta");

#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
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
