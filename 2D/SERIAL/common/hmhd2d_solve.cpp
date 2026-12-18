#include "hmhd2d_class.hpp"
#include "mhd2d_io.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace {

struct HallTrace{
  double v[7]; // rho, h_normal, h_tangent, h_binormal, B_tangent, B_binormal, energy
  double ct;   // Linearly reconstructed induction flux for CUCT
};

}

void HMHD2D::hall_(double dt)
{
  if (di == 0.0 || dt == 0.0) return;
  static const double rk_fac[3][2]={{0.0,1.0},{0.5+(R_K-2)*0.25,0.5-(R_K-2)*0.25},{1./3.,2./3.}};
  constexpr auto func_lr=interpol[ODR-1];
  constexpr auto lfun_lr=l_interp[ODR-1];
  constexpr auto func_df=df1[ODR-1];
  const double dtdx=dt/dx,dtdy=dt/dy;
  constexpr double alpha=std::clamp<double>(HDCOEF,0.0,1.0); // Hyper diffusion coef.
  // Use the same electron-inertia cap for the LF flux and the Hall timestep.
  const double vphix=whistler_factor(M_PI*std::abs(di)/dx);
  const double vphiy=whistler_factor(M_PI*std::abs(di)/dy);

  constexpr auto func_bc=fcen[ODR-1];
  const double idx=1.0/dx,idy=1.0/dy;
  const int centered[4]={0,0,0,0};
  // Components proportional to -d_y Bz, +d_x Bz, -d_x By and +d_y Bx.
  // The two terms of hz can have different reflection parities.
  const auto hall_parity=[](int field, int density, bool normal_derivative, int velocity){
    if (field == 0 && density == 0) return 0;
    if (std::abs(field) == 1 && std::abs(density) == 1){
      return (normal_derivative ? -field : field)*density;
    }
    return velocity; // Same fallback for prescribed boundaries as in HMHD1D.
  };
  const int hall_x[]={hall_parity(dnxs[6],dnxs[0],false,dnxs[1]),
                      hall_parity(dnxs[6],dnxs[0],true, dnxs[2]),
                      hall_parity(dnxs[5],dnxs[0],true, dnxs[3]),
                      hall_parity(dnxs[4],dnxs[0],false,dnxs[3])};
  const int hall_y[]={hall_parity(dnys[6],dnys[0],true, dnys[1]),
                      hall_parity(dnys[6],dnys[0],false,dnys[2]),
                      hall_parity(dnys[5],dnys[0],false,dnys[3]),
                      hall_parity(dnys[4],dnys[0],true, dnys[3])};
  const bool split_z=(hall_x[2] != hall_x[3] || hall_y[2] != hall_y[3]);

  // The caller's workspace is shared by the OpenMP team and reused across substeps.
  const std::size_t cells=nd;
  static thread_local std::vector<double> work;
  static thread_local std::vector<HallTrace> traces;
  const std::size_t required_size=(de == 0.0 ? 11 : 14)*cells;
  resize_work(work,required_size);
  resize_work(traces,2*cells);
  double *old=work.data();                  // Bx, By, Bz, E before RK stage 1
  double *hz_y=old+4*cells;
  double *fx_bz=hz_y+cells,*fx_en=fx_bz+cells,*fy_bz=fx_en+cells,*fy_en=fy_bz+cells;
  double *ct_flux=fy_en+cells,*ez=ct_flux+cells;
  HallTrace *left=traces.data(),*right=left+cells;
  double *bc[]={cx,cy};

  // Density is frozen during a Hall substep, including the cells used in LF speeds.
  for (int ss=0;ss<nd;ss++){
    if (!(ro[ss] > 0.0) || !std::isfinite(ro[ss])){
      mhd2d_io::abort_run("Hall flux requires finite positive density, including ghost cells.");
    }
  }
  for (int m=0;m<(HALLP ? 3 : 4);m++) cpy_array(old+m*cells,val[4+m],nd);

  for (int rk=0;rk<R_K;rk++){
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int j=yoff;j<ny-yoff;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i=xoff;i<nx-xoff;i++){
        const int ss=nx*j+i;
        cx[ss]=bcell(bx+ss,1,func_bc);
        cy[ss]=bcell(by+ss,nx,func_bc);
      }
    }
    bound(bc,2,centered,dnxs+4,centered,dnys+4);

    // Store initial primitive variables, added by TM
    if (rk == 0){
#ifdef _OPENMP
#pragma omp parallel for simd
#endif
      for (int ss=0;ss<nd;ss++) prmtv(ss);
    }

    if (split_z){
#ifdef _OPENMP
#pragma omp parallel for
#endif
      for (int j=yoff;j<ny-yoff;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int i=xoff;i<nx-xoff;i++){
          const int ss=nx*j+i;
          hallv(ss,idx,idy,false);
          // Extend the two terms of hz separately when their parities differ.
          const double fac=di/ro[ss];
          hz[ss]=-fac*func_rotc(&cx[ss],&cy[ss],idx,0.0,1,0);
          hz_y[ss]=-fac*func_rotc(&cx[ss],&cy[ss],0.0,idy,0,nx);
        }
      }
    } else{
#ifdef _OPENMP
#pragma omp parallel for
#endif
      for (int j=yoff;j<ny-yoff;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int i=xoff;i<nx-xoff;i++){
          const int ss=nx*j+i;
          hallv(ss,idx,idy,true);
        }
      }
    }
    double *h[]={hx,hy,hz,hz_y};
    bound(h,split_z ? 4 : 3,centered,hall_x,centered,hall_y);
    if (split_z){
#ifdef _OPENMP
#pragma omp parallel for simd
#endif
      for (int ss=0;ss<nd;ss++) hz[ss]+=hz_y[ss];
    }
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
      // Cyclic coordinates (n,t,u) are (x,y,z) at x-faces and (y,z,x) at y-faces.
      for (int dir=0;dir<2;dir++){
        const bool along_x=(dir == 0);
        const int normal=along_x ? 1 : nx;
        const int first_i=along_x ? 2 : 0, last_i=along_x ? nx-2 : nx;
        const int first_j=along_x ? 0 : 2, last_j=along_x ? ny : ny-2;
        const int face_i=along_x ? 3 : 0, face_j=along_x ? 0 : 3;
        const double *hn=along_x ? hx : hy,*ht_plane=along_x ? hy : hx;
        const double *bn=along_x ? bx : by,*bt_plane=along_x ? cy : cx;
        const double *state[]={ro,hn,along_x ? hy : hz,along_x ? hz : hx,
                               along_x ? cy : bz,along_x ? bz : cx,en};
        const double vphi=along_x ? vphix : vphiy;
        double *f_bz=along_x ? fx_bz : fy_bz,*f_en=along_x ? fx_en : fy_en;

#ifdef _OPENMP
#pragma omp for
#endif
        for (int j=first_j;j<last_j;j++){
          for (int i=first_i;i<last_i;i++){
            const int ss=nx*j+i;
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int m=1;m<6;m++){ // Reconstruction of ro and en is not required
              mhd_lr_single(state[m]+ss,normal,func_lr,&left[ss+normal].v[m],&right[ss].v[m]);
            }
            mhd_lr_fb(hn+ss,ht_plane+ss,bn+ss,bt_plane+ss,normal,lfun_lr,
                      &left[ss+normal].ct,&right[ss].ct);
          }
        }

#ifdef _OPENMP
#pragma omp for
#endif
        for (int j=face_j;j<last_j;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
          for (int i=face_i;i<last_i;i++){
            const int ss=nx*j+i;
            const double *l=left[ss].v,*r=right[ss].v;
            const double rho=std::min(ro[ss-normal],ro[ss]);
            const double smax=std::max(std::abs(l[1]),std::abs(r[1]))+vphi*std::abs(bn[ss])/rho;
            double ft,fu;
            calc_flux_hall_lf(l[0],l[1],l[2],l[3],l[4],l[5],l[6],
                              r[0],r[1],r[2],r[3],r[4],r[5],r[6],
                              bn[ss],smax,&ft,&fu,&f_en[ss]);
            if constexpr (alpha > 0.0){
              // Apply the 1D Hall hyperdiffusion along the face normal, before CUCT.
              const double *bt=state[4]+ss,*bu=state[5]+ss;
              const double scale=0.125*alpha*smax;
              const double dft=scale*(bt[normal]-3.0*(bt[0]-bt[-normal])-bt[-2*normal]);
              const double dfu=scale*(bu[normal]-3.0*(bu[0]-bu[-normal])-bu[-2*normal]);
              ft+=dft;
              fu+=dfu;
#if (!HALLP)
              f_en[ss]+=dft*(0.5*(bt[-normal]+bt[0]));
              f_en[ss]+=dfu*(0.5*(bu[-normal]+bu[0]));
#endif
            }
            // CUCT keeps the full upwind part and half the central part from each axis.
            const double central=0.5*(left[ss].ct+right[ss].ct);
            const double fb=along_x ? fu : ft;
            const double fc=along_x ? ft : fu;
            f_bz[ss]=fb;
            ct_flux[ss]=fc-0.5*central;
          }
        }

        // The corner uses the left trace from ss-step and the right trace from ss.
        const auto corner=[&](int ss, int step){
          double l,r,unused;
          mhd_lr_single(ct_flux+ss-step,step,lfun_lr,&l,&unused);
          mhd_lr_single(ct_flux+ss,step,lfun_lr,&unused,&r);
          return 0.5*(l+r);
        };
        if (along_x){
#ifdef _OPENMP
#pragma omp for
#endif
          for (int j=3;j<ny-2;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int i=3;i<nx-2;i++){
              const int ss=nx*j+i;
              ez[ss]=-corner(ss,nx); // -Fx(By)
            }
          }
        } else{
#ifdef _OPENMP
#pragma omp for
#endif
          for (int j=3;j<ny-2;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int i=3;i<nx-2;i++){
              const int ss=nx*j+i;
              ez[ss]+=corner(ss,1);  // +Fy(Bx)
            }
          }
        }
      }

      crcte(fx_bz,fy_bz,HALLP ? nullptr : fx_en,HALLP ? nullptr : fy_en,ez,1,ez+cells);

      // Cell-centered Bz and total energy use face fluxes; both CT fields share Ez.
#ifdef _OPENMP
#pragma omp for nowait
#endif
      for (int j=yoff;j<ny-yoff;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int i=xoff;i<nx-xoff;i++){
          const int ss=nx*j+i;
          mhd_updt2d(bz+ss,old[2*cells+ss],fx_bz+ss,fy_bz+ss,dtdx,dtdy,rk_fac[rk],1,nx,func_df);
#if (!HALLP)
          mhd_updt2d(en+ss,old[3*cells+ss],fx_en+ss,fy_en+ss,dtdx,dtdy,rk_fac[rk],1,nx,func_df);
#endif
        }
      }
#ifdef _OPENMP
#pragma omp for nowait
#endif
      for (int j=yoff;j<ny-yoff;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int i=xoff;i<=nx-xoff;i++){
          const int ss=nx*j+i;
          mhd_updt2d_ctb(bx+ss,old[ss],ez+ss,dtdy,rk_fac[rk],nx,func_df);
        }
      }
#ifdef _OPENMP
#pragma omp for
#endif
      for (int j=yoff;j<=ny-yoff;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int i=xoff;i<nx-xoff;i++){
          const int ss=nx*j+i;
          mhd_updt2d_ctb(by+ss,old[cells+ss],ez+ss,-dtdx,rk_fac[rk],1,func_df);
        }
      }
    }
    bound(val,nm,stxs,dnxs,stys,dnys);
  }

  // Re-calculate total energy to preserve positive pressure during Hall update, added by TM
#ifdef _OPENMP
#pragma omp parallel for
#endif
  for (int j=yoff;j<ny-yoff;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int i=xoff;i<nx-xoff;i++){
      const int ss=nx*j+i;
      cx[ss]=bcell(bx+ss,1,func_bc);
      cy[ss]=bcell(by+ss,nx,func_bc);
    }
  }
  bound(bc,2,centered,dnxs+4,centered,dnys+4);
#ifdef _OPENMP
#pragma omp parallel for simd
#endif
  for (int ss=0;ss<nd;ss++){
#if (HALLP)
    // Re-calculation on ALL cells
    en[ss]=mhd_energy(ro[ss],vx[ss],vy[ss],vz[ss],cx[ss],cy[ss],cz[ss],pr[ss],gam);
#else
    // Re-calculation only on cells with nonpositive pressure
    if (mhd_ieos(ro[ss],vx[ss],vy[ss],vz[ss],cx[ss],cy[ss],cz[ss],en[ss],gam) <= 0.0){
      en[ss]=mhd_energy(ro[ss],vx[ss],vy[ss],vz[ss],cx[ss],cy[ss],cz[ss],pr[ss],gam);
    }
#endif
  }
}
