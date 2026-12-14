#include "mhd2d_class.hpp"

#include <cstddef>
#include <vector>

template<bool Gravity, bool Dissipation>
void MHD2D::ideal_impl(double dt)
{
  // Advance the ideal and enabled dissipative fluxes in the same RK stages.
  int i,j,ss,rk;
  static const double rk_fac[3][2]={{0.0,1.0},{0.5+(R_K-2)*0.25,0.5-(R_K-2)*0.25},{1./3.,2./3.}};
  const int nxy=nx*ny;
  const double dtdx=dt/dx,dtdy=dt/dy;
  const auto func_flux=riemann[RMN];
  const auto lfun_lr=l_interp[ODR-1];
  const auto func_lr=interpol[ODR-1];
  const auto func_bc=fcen[ODR-1];
  const auto func_df=df1[ODR-1];

  const std::size_t cell_size=static_cast<std::size_t>(nxy);
  const std::size_t work_size=static_cast<std::size_t>(nm)*cell_size;
  const std::size_t required_size=5*work_size+7*cell_size;
  // Reuse the calling thread's storage; worker threads share the pointers below.
  // Resize only before entering OpenMP regions. Same-thread reentrant calls are unsupported.
  static thread_local std::vector<double> work;
  if (work.size() != required_size) work.resize(required_size);
  double *ut=work.data();
  double *ul=ut+work_size;
  double *ur=ul+work_size;
  double *fx=ur+work_size;
  double *fy=fx+work_size;
  double *ql=fy+work_size;
  double *qr=ql+cell_size;
  double *fc=qr+cell_size;
  double *ez=fc+cell_size;
  double *ct=ez+cell_size;
  double *dvx=ct+cell_size;
  double *dvy=dvx+cell_size;

  // Bz @ cell center
  cz=bz;
  
  /* Copy current data */
  for (i=0;i<nm;i++){
    cpy_array(&ut[i*nxy],val[i],nxy);
  }

  /* Runge-Kutta stage */
  for (rk=0;rk<R_K;rk++){
    
#ifdef _OPENMP
#pragma omp parallel private(i,j,ss)
#endif
    {

      /* Bx and By at cell center */
#ifdef _OPENMP
#pragma omp for nowait
#endif
      for (j=0;j<ny;j++){
#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
	for (i=1;i<nx-2;i++){
	  ss=nx*j+i;
	  cx[ss]=bcell(&bx[ss], 1,func_bc);
	}
      }
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=1;j<ny-2;j++){
#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
	for (i=0;i<nx;i++){
	  ss=nx*j+i;
	  cy[ss]=bcell(&by[ss],nx,func_bc);
	}
      }
#ifdef _OPENMP
#pragma omp single
#endif
      {
	int stx[2]={0,0},sty[2]={0,0};
	double *pc[]={cx,cy};
	bound(pc,2,stx,&dnxs[4],sty,&dnys[4]);
      }

      /* Primitive variable at cell center */
#ifdef _OPENMP
#pragma omp for
#endif
      for (ss=0;ss<nxy;ss++){
	if constexpr (Gravity){
	  MHD::prmtv_gravity(ss);
	} else{
	  MHD::prmtv(ss);
	}
	ez[ss]=0.0;		/* Necessary initialize at cell corner */
	ct[ss]=0.5;
      }

      /* CUCT upwind weighting (x-y plane for Ez) */
#if (CTW)
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=1;j<ny;j++){
#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
	for (i=1;i<nx;i++){
	  ss=nx*j+i;
	  ct[ss]=mhd_cuct_weight(&ro[ss],&vx[ss],&vy[ss],&bx[ss],&by[ss],1,nx);
	}
      }
#endif
      
      /* dvx and dvy at cell center for shock detection */
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=1;j<ny-1;j++){
#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
	for (i=1;i<nx-1;i++){
	  ss=nx*j+i;
	  dvx[ss]=min((vx[nx*j+(i+1)]-vx[nx*j+i]),(vx[nx*j+i]-vx[nx*j+(i-1)]));
	  dvy[ss]=min((vy[nx*(j+1)+i]-vy[nx*j+i]),(vy[nx*j+i]-vy[nx*(j-1)+i]));
	}
      }
#ifdef _OPENMP
#pragma omp single
#endif
      {
	int stx[2]={0,0},sty[2]={0,0};
	int dnx[2]={-dnxs[1],dnxs[2]},dny[2]={dnys[1],-dnys[2]};
	double *pv[]={dvx,dvy};
	bound(pv,2,stx,dnx,sty,dny);
      }

      /* Primitive variable at cell face along X */
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=0;j<ny;j++){
	int sl,sr;
	for (i=2;i<nx-2;i++){
	  ss=nx*j+i;
	  sl=nx*j+(i+1);
	  sr=nx*j+i;
	  double vl[7],vr[7];
	  mhd_lrstate(&ro[ss],&vx[ss],&vy[ss],&vz[ss],&cy[ss],&cz[ss],&pr[ss],
		      cx[ss],gam,1,func_lr,vl,vr);
	  /* Left-face @ i+1/2 */
	  ul[nm*sl+0]=vl[0];	/* ro */
	  ul[nm*sl+1]=vl[1];	/* vx */
	  ul[nm*sl+2]=vl[2];	/* vy */
	  ul[nm*sl+3]=vl[3];	/* vz */
	  ul[nm*sl+4]=bx[sl];	/* bx */
	  ul[nm*sl+5]=vl[4];	/* by */
	  ul[nm*sl+6]=vl[5];	/* bz */
	  ul[nm*sl+7]=vl[6];	/* pr */
	  /* Right-face @ i-1/2 */
	  ur[nm*sr+0]=vr[0];	/* ro */
	  ur[nm*sr+1]=vr[1];	/* vx */
	  ur[nm*sr+2]=vr[2];	/* vy */
	  ur[nm*sr+3]=vr[3];	/* vz */
	  ur[nm*sr+4]=bx[sr];	/* bx */
	  ur[nm*sr+5]=vr[4];	/* by */
	  ur[nm*sr+6]=vr[5];	/* bz */
	  ur[nm*sr+7]=vr[6];	/* pr */
	}
#ifdef _OPENMP
#pragma omp simd private(ss,sl,sr)
#endif
	for (i=2;i<nx-2;i++){
	  ss=nx*j+i;
	  sl=nx*j+(i+1);
	  sr=nx*j+i;
	  double vl,vr;
	  /* Linear interpolation of numerical flux of By */
	  mhd_lr_fb(&vx[ss],&vy[ss],&bx[ss],&cy[ss],1,lfun_lr,&vl,&vr);
	  ql[sl]=vl;		/* by*vx-bx*vy @ i+1/2 Left */
	  qr[sr]=vr;		/* by*vx-bx*vy @ i-1/2 Right */
	}
      }

      /* Numerical flux at cell face along X */
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=0;j<ny;j++){
#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
	for (i=3;i<nx-2;i++){
	  ss=nx*j+i;
	  double flux[8]={0},bn=0.5*(ul[nm*ss+4]+ur[nm*ss+4]);
	  double dvsd[2]={(vx[nx*j+i]-vx[nx*j+(i-1)]),min(dvy[nx*j+(i-1)],dvy[nx*j+i])};
	  func_flux(ul[nm*ss+0],ul[nm*ss+1],ul[nm*ss+2],ul[nm*ss+3],ul[nm*ss+5],ul[nm*ss+6],ul[nm*ss+7],
		    ur[nm*ss+0],ur[nm*ss+1],ur[nm*ss+2],ur[nm*ss+3],ur[nm*ss+5],ur[nm*ss+6],ur[nm*ss+7],
		    bn,gam,dvsd,
		    &flux[0],&flux[1],&flux[2],&flux[3],&flux[5],&flux[6],&flux[7]);
	  
	  fx[nm*ss+0]=flux[0];	/* ro */
	  fx[nm*ss+1]=flux[1];	/* mx */
	  fx[nm*ss+2]=flux[2];	/* my */
	  fx[nm*ss+3]=flux[3];	/* mz */
	  fx[nm*ss+4]=0;	/* bx */
	  fx[nm*ss+5]=flux[5];	/* by */
	  fx[nm*ss+6]=flux[6];	/* bz */
	  fx[nm*ss+7]=flux[7];	/* en */
	  if constexpr (Gravity){
	    fx[nm*ss+7]+=flux[0]*0.5*(phi_g[ss-1]+phi_g[ss]);
	  }
	  /* Split central and upwind parts in numerical flux of By */
	  fc[ss]=0.5*(ql[ss]+qr[ss]); /* Central part */
	  fx[nm*ss+5]-=fc[ss];	      /* Upwind part */
	}
      }

      /* Numerical flux of By at cell corner along Y */
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=2;j<ny-2;j++){
	int sl,sr;
#ifdef _OPENMP
#pragma omp simd private(ss,sl,sr)
#endif
	for (i=3;i<nx-2;i++){
	  ss=nx*j+i;
	  sl=nx*(j+1)+i;
	  sr=nx*j+i;
	  double vl[2],vr[2];
	  mhd_lr_single(&fx[nm*ss+5],nm*nx,lfun_lr,&vl[0],&vr[0]); /* Upwind part */
	  mhd_lr_single(&fc[ss],nx,lfun_lr,&vl[1],&vr[1]); /* Central part */
	  ul[2*sl+0]=vl[0];
	  ur[2*sr+0]=vr[0];
	  ul[2*sl+1]=vl[1];
	  ur[2*sr+1]=vr[1];
	}
      }

      /* E-field at cell corner along Y */
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=3;j<ny-2;j++){
#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
	for (i=3;i<nx-2;i++){
	  ss=nx*j+i;
	  ez[ss]+=-0.5*((ul[2*ss+0]+ur[2*ss+0])+(1.0-ct[ss])*(ul[2*ss+1]+ur[2*ss+1]));
	}
      }

      /* Primitive variable at cell face along Y */
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=2;j<ny-2;j++){
	int sl,sr;
	for (i=0;i<nx;i++){
	  ss=nx*j+i;
	  sl=nx*(j+1)+i;
	  sr=nx*j+i;
	  double vl[7],vr[7];
	  mhd_lrstate(&ro[ss],&vy[ss],&vz[ss],&vx[ss],&cz[ss],&cx[ss],&pr[ss],
		      cy[ss],gam,nx,func_lr,vl,vr);
	  /* Left-face @ j+1/2 */
	  ul[nm*sl+0]=vl[0];	/* ro */
	  ul[nm*sl+1]=vl[1];	/* vy */
	  ul[nm*sl+2]=vl[2];	/* vz */
	  ul[nm*sl+3]=vl[3];	/* vx */
	  ul[nm*sl+4]=by[sl];	/* by */
	  ul[nm*sl+5]=vl[4];	/* bz */
	  ul[nm*sl+6]=vl[5];	/* bx */
	  ul[nm*sl+7]=vl[6];	/* pr */
	  /* Right-face @ j-1/2 */
	  ur[nm*sr+0]=vr[0];	/* ro */
	  ur[nm*sr+1]=vr[1];	/* vy */
	  ur[nm*sr+2]=vr[2];	/* vz */
	  ur[nm*sr+3]=vr[3];	/* vx */
	  ur[nm*sr+4]=by[sr];	/* by */
	  ur[nm*sr+5]=vr[4];	/* bz */
	  ur[nm*sr+6]=vr[5];	/* bx */
	  ur[nm*sr+7]=vr[6];	/* pr */
	}
#ifdef _OPENMP
#pragma omp simd private(ss,sl,sr)
#endif
	for (i=0;i<nx;i++){
	  ss=nx*j+i;
	  sl=nx*(j+1)+i;
	  sr=nx*j+i;
	  double vl,vr;
	  /* Linear interpolation of numerical flux of Bx */
	  mhd_lr_fb(&vy[ss],&vx[ss],&by[ss],&cx[ss],nx,lfun_lr,&vl,&vr);
	  ql[sl]=vl;		/* bx*vy-by*vx @ j+1/2 Left */
	  qr[sr]=vr;		/* bx*vy-by*vx @ j-1/2 Right */
	}
      }

      /* Numerical flux at cell face along Y */
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=3;j<ny-2;j++){
#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
	for (i=0;i<nx;i++){
	  ss=nx*j+i;
	  double flux[8]={0},bn=0.5*(ul[nm*ss+4]+ur[nm*ss+4]);
	  double dvsd[2]={(vy[nx*j+i]-vy[nx*(j-1)+i]),min(dvx[nx*(j-1)+i],dvx[nx*j+i])};
	  func_flux(ul[nm*ss+0],ul[nm*ss+1],ul[nm*ss+2],ul[nm*ss+3],ul[nm*ss+5],ul[nm*ss+6],ul[nm*ss+7],
		    ur[nm*ss+0],ur[nm*ss+1],ur[nm*ss+2],ur[nm*ss+3],ur[nm*ss+5],ur[nm*ss+6],ur[nm*ss+7],
		    bn,gam,dvsd,
		    &flux[0],&flux[1],&flux[2],&flux[3],&flux[5],&flux[6],&flux[7]);

	  fy[nm*ss+0]=flux[0];	/* ro */
	  fy[nm*ss+2]=flux[1];	/* my */
	  fy[nm*ss+3]=flux[2];	/* mz */
	  fy[nm*ss+1]=flux[3];	/* mx */
	  fy[nm*ss+5]=0;	/* by */
	  fy[nm*ss+6]=flux[5];	/* bz */
	  fy[nm*ss+4]=flux[6];	/* bx */
	  fy[nm*ss+7]=flux[7];	/* en */
	  if constexpr (Gravity){
	    fy[nm*ss+7]+=flux[0]*0.5*(phi_g[ss-nx]+phi_g[ss]);
	  }
	  /* Split central and upwind parts in numerical flux of Bx */
	  fc[ss]=0.5*(ql[ss]+qr[ss]); /* Central part */
	  fy[nm*ss+4]-=fc[ss];	      /* Upwind part */
	}
      }

      /* Numerical flux of Bx at cell corner along X */
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=3;j<ny-2;j++){
	int sl,sr;
#ifdef _OPENMP
#pragma omp simd private(ss,sl,sr)
#endif
	for (i=2;i<nx-2;i++){
	  ss=nx*j+i;
	  sl=nx*j+(i+1);
	  sr=nx*j+i;
	  double vl[2],vr[2];
	  mhd_lr_single(&fy[nm*ss+4],nm,lfun_lr,&vl[0],&vr[0]); /* Upwind part */
	  mhd_lr_single(&fc[ss],1,lfun_lr,&vl[1],&vr[1]);	/* Central part */
	  ul[2*sl+0]=vl[0];
	  ur[2*sr+0]=vr[0];
	  ul[2*sl+1]=vl[1];
	  ur[2*sr+1]=vr[1];
	}
      }

      /* E-field at cell corner along X */
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=3;j<ny-2;j++){
#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
	for (i=3;i<nx-2;i++){
	  ss=nx*j+i;
	  ez[ss]+=+0.5*((ul[2*ss+0]+ur[2*ss+0])+ct[ss]*(ul[2*ss+1]+ur[2*ss+1]));
	}
      }

      // Select the active terms outside the face loops. Reuse reconstruction storage.
      if constexpr (Dissipation){
        if (nu == nullptr) add_dissipative_fluxes<false,true>(fx,fy,ez,ul);
        else if (eta == nullptr) add_dissipative_fluxes<true,false>(fx,fy,ez,ul);
        else add_dissipative_fluxes<true,true>(fx,fy,ez,ul);
      }

      // Correct the combined induction and energy fluxes in Hall MHD.
      crcte(fx+6,fy+6,fx+7,fy+7,ez,nm,ul);

      /* Update variables at cell center */
#ifdef _OPENMP
#pragma omp for nowait
#endif
      for (j=yoff;j<ny-yoff;j++){
#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
	for (i=xoff;i<nx-xoff;i++){
	  ss=nx*j+i;
	  double *val1[]={val[0]+ss,val[1]+ss,val[2]+ss,val[3]+ss,val[4]+ss,val[5]+ss,val[6]+ss,val[7]+ss};
	  double val0[]={ut[0*nxy+ss],ut[1*nxy+ss],ut[2*nxy+ss],ut[3*nxy+ss],ut[4*nxy+ss],ut[5*nxy+ss],ut[6*nxy+ss],ut[7*nxy+ss]};
	  const double ro_stage=Gravity ? ro[ss] : 0.0; // Density before this RK stage updates it
	  mhd_updt2d(val1[0],val0[0],&fx[nm*ss+0],&fy[nm*ss+0],dtdx,dtdy,rk_fac[rk],nm,nm*nx,func_df); // ro
	  mhd_updt2d(val1[1],val0[1],&fx[nm*ss+1],&fy[nm*ss+1],dtdx,dtdy,rk_fac[rk],nm,nm*nx,func_df); // mx
	  mhd_updt2d(val1[2],val0[2],&fx[nm*ss+2],&fy[nm*ss+2],dtdx,dtdy,rk_fac[rk],nm,nm*nx,func_df); // my
	  mhd_updt2d(val1[3],val0[3],&fx[nm*ss+3],&fy[nm*ss+3],dtdx,dtdy,rk_fac[rk],nm,nm*nx,func_df); // mz
	  mhd_updt2d(val1[6],val0[6],&fx[nm*ss+6],&fy[nm*ss+6],dtdx,dtdy,rk_fac[rk],nm,nm*nx,func_df); // bz
	  mhd_updt2d(val1[7],val0[7],&fx[nm*ss+7],&fy[nm*ss+7],dtdx,dtdy,rk_fac[rk],nm,nm*nx,func_df); // en
	  if constexpr (Gravity){
	    mx[ss]-=rk_fac[rk][1]*ro_stage*0.5*(phi_g[ss+1]-phi_g[ss-1])*dtdx;
	    my[ss]-=rk_fac[rk][1]*ro_stage*0.5*(phi_g[ss+nx]-phi_g[ss-nx])*dtdy;
	  }
	}
      }
      /* Update CT Bx */
#ifdef _OPENMP
#pragma omp for nowait
#endif
      for (j=yoff;j<ny-yoff;j++){
#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
	for (i=xoff;i<nx-xoff+1;i++){
	  ss=nx*j+i;
	  mhd_updt2d_ctb(&bx[ss],ut[4*nxy+ss],&ez[ss],+dtdy,rk_fac[rk],nx,func_df);
	}
      }
      /* Update CT By */
#ifdef _OPENMP
#pragma omp for
#endif
      for (j=yoff;j<ny-yoff+1;j++){
#ifdef _OPENMP
#pragma omp simd private(ss)
#endif
	for (i=xoff;i<nx-xoff;i++){
	  ss=nx*j+i;
	  mhd_updt2d_ctb(&by[ss],ut[5*nxy+ss],&ez[ss],-dtdx,rk_fac[rk], 1,func_df);
	}
      }

    } /* OpenMP */

    /* Boundary condition */
    bound(val,nm,stxs,dnxs,stys,dnys);
  }
}

void MHD2D::ideal(double dt)
{
  if (nu != nullptr || eta != nullptr){
    if (phi_g != nullptr) ideal_impl<true,true>(dt);
    else ideal_impl<false,true>(dt);
  } else if (phi_g != nullptr){
    ideal_impl<true,false>(dt);
  } else{
    ideal_impl<false,false>(dt);
  }
}

template<bool Viscosity, bool Resistivity>
void MHD2D::add_dissipative_fluxes(double *fx, double *fy, double *ez, double *work)
{
  // Called collectively by the RK team after CUCT, before any electric-field correction.
  double *ex_eta=work,*ey_eta=ex_eta+nd,*ez_eta=ey_eta+nd;
  const double idx=1.0/dx,idy=1.0/dy;
  const auto func_fc=fcen[ODR-1];
  const auto func_df=df1[ODR-1];

  if constexpr (Resistivity){
#ifdef _OPENMP
#pragma omp for
#endif
    for (int j=2;j<ny-1;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i=2;i<nx-1;i++){
        const int ss=nx*j+i;
        mhd_ct_eres(bx+ss,by+ss,bz+ss,eta+ss,idx,idy,0.0,1,nx,0,func_df,
                    ex_eta+ss,ey_eta+ss,ez_eta+ss);
        ez[ss]+=ez_eta[ss];
      }
    }
  }

  // Include the extra faces used by the fourth-order divergence and the Hall filter.
#ifdef _OPENMP
#pragma omp for
#endif
  for (int j=yoff-1;j<=ny-yoff+1;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int i=xoff-1;i<=nx-xoff+1;i++){
      const int ss=nx*j+i;
      double fen_x=0.0,fen_y=0.0;
      if constexpr (Viscosity){
        double fmx,fmy,fmz;
        const double rnu_x=0.5*(ro[ss-1]*nu[ss-1]+ro[ss]*nu[ss]);
        calc_flux_viscous(vx+ss,vy+ss,vz+ss,rnu_x,idx,idy,0.0,1,nx,0,func_fc,func_df,
                          &fmx,&fmy,&fmz,&fen_x);
        fx[nm*ss+1]+=fmx;
        fx[nm*ss+2]+=fmy;
        fx[nm*ss+3]+=fmz;

        const double rnu_y=0.5*(ro[ss-nx]*nu[ss-nx]+ro[ss]*nu[ss]);
        calc_flux_viscous(vy+ss,vz+ss,vx+ss,rnu_y,idy,0.0,idx,nx,0,1,func_fc,func_df,
                          &fmy,&fmz,&fmx,&fen_y);
        fy[nm*ss+1]+=fmx;
        fy[nm*ss+2]+=fmy;
        fy[nm*ss+3]+=fmz;
      }
      if constexpr (Resistivity){
        double fbz,fen_res,unused_ct_flux;
        calc_flux_resistive(by+ss,bz+ss,ey_eta+ss,ez_eta+ss,1,nx,0,func_fc,
                            &unused_ct_flux,&fbz,&fen_res);
        fx[nm*ss+6]+=fbz; // +Ey
        fen_x+=fen_res;

        calc_flux_resistive(bz+ss,bx+ss,ez_eta+ss,ex_eta+ss,nx,0,1,func_fc,
                            &fbz,&unused_ct_flux,&fen_res);
        fy[nm*ss+6]+=fbz; // -Ex
        fen_y+=fen_res;
      }
      fx[nm*ss+7]+=fen_x;
      fy[nm*ss+7]+=fen_y;
    }
  }
}
