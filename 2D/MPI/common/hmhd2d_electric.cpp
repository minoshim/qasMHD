#include "hmhd2d_class.hpp"
#include "mhd2d_io.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <type_traits>

int HMHD2D::electric_bc(int axis, int component) const
{
  const int flag=(axis == 0 ? ednxs : ednys)[component];
  if (flag != auto_electric_bc) return flag;

  const int *dn=(axis == 0) ? dnxs : dnys;
  const int *b=dn+4;
  const auto product=[](int a, int b){
    if (a == 0 && b == 0) return 0; // Both factors are periodic.
    if ((a == 1 || a == -1) && (b == 1 || b == -1)) return a*b;
    return auto_electric_bc;
  };
  const auto agree=[](int a, int b){ return (a == b) ? a : auto_electric_bc; };
  const auto cross=[&](const int v[]){
    const int j=(component+1)%3,k=(component+2)%3;
    return agree(product(v[j],b[k]),product(v[k],b[j]));
  };

  // rho E = -m x B + di (curl B) x B. An overall minus sign preserves parity.
  int numerator=cross(dn+1); // Momentum flags, before division by rho
  if (di != 0.0){
    const auto derivative=[axis](int parity, int deriv_axis){
      if (parity == 1 || parity == -1) return (deriv_axis == axis) ? -parity : parity;
      return (parity == 0) ? 0 : auto_electric_bc;
    };
    // Jx = dy Bz, Jy = -dx Bz, Jz = dx By - dy Bx.
    const int current[]={derivative(b[2],1),derivative(b[2],0),
                         agree(derivative(b[1],0),derivative(b[0],1))};
    numerator=agree(numerator,cross(current));
  }
  return product(numerator,dn[0]); // rho and 1/rho have the same parity.
}

void HMHD2D::report_electric_bc_error() const
{
  // Report all entries together so a case can be configured in one edit.
  for (int axis=0;axis<2;axis++){
    for (int c=0;c<3;c++){
      const int flag=electric_bc(axis,c);
      if (flag >= -1 && flag <= 1) continue;
      std::fprintf(stderr,"%s boundary for E%c along %c. Set edn%cs[%d] to 0, +1 or -1 in the case's paras().\n",
                   flag == auto_electric_bc ? "Ambiguous" : "Invalid electric",
                   "xyz"[c],"xy"[axis],"xy"[axis],c);
    }
  }
  mhd2d_io::abort_run("Invalid Hall electric-field boundary conditions.");
}

void HMHD2D::crcte(double *fx_bz, double *fy_bz, double *fx_en, double *fy_en,
                   double *ez, int stride, double *delta)
{
  if (de == 0.0) return;
  double *delta_fx=delta,*delta_fy=delta_fx+nd,*delta_ez=delta_fy+nd;
  const auto correct=[&](int component, double *field, int step, double *increment){
    const int dnx=electric_bc(0,component),dny=electric_bc(1,component);
    if (dnx < -1 || dnx > 1 || dny < -1 || dny > 1) report_electric_bc_error();
    // Ex is on y-faces, Ey on x-faces, and Ez at corners.
    eorg2enew_cg(field,step,increment,component != 0,component != 1,dnx,dny);
  };
  // MPI_THREAD_SERIALIZED: one thread runs the three distributed CG solves
  // in the same order on every rank. The RK team then shares their increments.
#ifdef _OPENMP
#pragma omp single
#endif
  {
    if (!std::isfinite(de) || de < 0.0) mhd2d_io::abort_run("Invalid electron inertial length in crcte().");
    correct(1,fx_bz,stride,delta_fx); // +Ey
    correct(0,fy_bz,stride,delta_fy); // -Ex
    correct(2,ez,1,delta_ez);
  }

  if (fx_en == nullptr && fy_en == nullptr) return;

  // Add (delta E x B) at each face. Interpolate the same corner increment used by CT.
  const auto func_bc=fcen[ODR-1];
#ifdef _OPENMP
#pragma omp for nowait
#endif
  for (int j=yoff;j<ny-yoff;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int i=xoff-1;i<=nx-xoff+1;i++){
      const int ss=nx*j+i;
      fx_en[stride*ss]+=0.5*(bz[ss-1]+bz[ss])*delta_fx[ss]
                       -0.5*(cy[ss-1]+cy[ss])*bcell(delta_ez+ss,nx,func_bc);
    }
  }
#ifdef _OPENMP
#pragma omp for
#endif
  for (int j=yoff-1;j<=ny-yoff+1;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int i=xoff;i<nx-xoff;i++){
      const int ss=nx*j+i;
      fy_en[stride*ss]+=0.5*(bz[ss-nx]+bz[ss])*delta_fy[ss]
                       +0.5*(cx[ss-nx]+cx[ss])*bcell(delta_ez+ss,1,func_bc);
    }
  }
}

void HMHD2D::eorg2enew_cg(double *field, int stride, double *delta,
                          int stx, int sty, int dnx, int dny)
{
  // (1 - de^2 Laplacian) Enew = Eorg, with the same unit reference density as HMHD1D.
  const int right=nx-xoff,top=ny-yoff;
  // Interior and periodic interfaces belong to the rank on the positive side.
  // Only staggered endpoints at physical walls need a prescribed value or weight.
  const int xl=(stx && mpi_ranx == 0) ? dnx : 0;
  const int xr=(stx && mpi_ranx == mpi_numx-1) ? dnx : 0;
  const int yb=(sty && mpi_rany == 0) ? dny : 0;
  const int yt=(sty && mpi_rany == mpi_numy-1) ? dny : 0;
  const auto bound_electric=[&](double *f){
    if (xl == -1) for (int j=yoff;j<top+sty;j++) f[nx*j+xoff]=0.0;
    if (xr == -1) for (int j=yoff;j<top+sty;j++) f[nx*j+right]=0.0;
    if (yb == -1) for (int i=xoff;i<right+stx;i++) f[nx*yoff+i]=0.0;
    if (yt == -1) for (int i=xoff;i<right+stx;i++) f[nx*top+i]=0.0;
    bound(&f,1,&stx,&dnx,&sty,&dny);
  };

  // Keep one copy of each periodic endpoint and omit prescribed Dirichlet values.
  // Each staggered Neumann endpoint carries half weight (one quarter at a corner).
  const bool weighted=(xl == 1 || xr == 1 || yb == 1 || yt == 1);
  const int ib=xoff+(xl == -1),ie=right+(xr == 1);
  const int jb=yoff+(yb == -1),je=top+(yt == 1);
  // Reduce both residual norms together, including ranks with zero local residual.
  const auto sum_residual=[](double& rr, double& rnorm){
    double norms[]={rr,rnorm};
    mpi2d_io::check_mpi(MPI_Allreduce(MPI_IN_PLACE,norms,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD),
                        "Hall CG residual reduction failed.");
    rr=norms[0];
    rnorm=norms[1];
  };
  constexpr auto d2f=(ODR <= 2) ? cal_d2f_2nd : cal_d2f_4th;
  const double ax=(de/dx)*(de/dx),ay=(de/dy)*(de/dy);
  const auto apply=[&](const double *f){
    const double column[5]={f[-2*nx],f[-nx],f[0],f[nx],f[2*nx]};
    return f[0]-ax*d2f(f)-ay*d2f(column+2);
  };
  const std::size_t size=nd;
  resize_work(electric_work,4*size+nx+ny);
  double *enew=electric_work.data(),*rk=enew+size,*pk=rk+size,*ap=pk+size;
  double *wx=ap+size,*wy=wx+nx;
  // Compute the endpoint weights once per solve, outside the SIMD reductions.
  for (int i=ib;i<ie;i++){
    wx[i]=((xl == 1 && i == xoff) || (xr == 1 && i == right)) ? 0.5 : 1.0;
  }
  for (int j=jb;j<je;j++){
    wy[j]=((yb == 1 && j == yoff) || (yt == 1 && j == top)) ? 0.5 : 1.0;
  }
  for (int j=jb;j<je;j++){
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int i=ib;i<ie;i++){
      const int ss=nx*j+i;
      enew[ss]=field[stride*ss];
    }
  }
  bound_electric(enew);
  double rr=0.0,rnorm0=0.0;
  const auto sum_initial=[&](auto use_weight){
    for (int j=jb;j<je;j++){
      const int row=nx*j;
#ifdef _OPENMP
#pragma omp simd reduction(+:rr,rnorm0)
#endif
      for (int ss=row+ib;ss<row+ie;ss++){
        const double w=use_weight ? wx[ss-row]*wy[j] : 1.0;
        pk[ss]=rk[ss]=enew[ss]-apply(enew+ss);
        rr+=w*rk[ss]*rk[ss];
        rnorm0+=w*std::abs(rk[ss]);
      }
    }
  };
  if (weighted) sum_initial(std::true_type{});
  else sum_initial(std::false_type{});
  sum_residual(rr,rnorm0);
  if (!std::isfinite(rr) || !std::isfinite(rnorm0)){
    for (int j=jb;j<je;j++){
      for (int i=ib;i<ie;i++){
        if (!std::isfinite(enew[nx*j+i])){
          const char *component=stx ? (sty ? "Ez" : "Ey") : "Ex";
          char message[160];
          std::snprintf(message,sizeof(message),"Nonfinite %s before Hall electric-field CG at step %d, i=%d, j=%d.",
                        component,n,i-xoff,j-yoff);
          mhd2d_io::abort_run(message);
        }
      }
    }
    mhd2d_io::abort_run("Nonfinite initial residual in Hall electric-field CG.");
  }

  const double tolerance=1e-8*rnorm0;
  double rnorm=rnorm0;
  const long long max_iter=(1LL*XMESH+2*xoff)*(1LL*YMESH+2*yoff);
  for (long long it=0;rnorm>tolerance;it++){
    if (it >= max_iter) mhd2d_io::abort_run("Hall electric-field CG reached its iteration limit.");
    bound_electric(pk);
    double pap=0.0;
    // Select the weighted or unit-weight kernel outside each SIMD loop.
    const auto sum_pap=[&](auto use_weight){
      for (int j=jb;j<je;j++){
        const int row=nx*j;
#ifdef _OPENMP
#pragma omp simd reduction(+:pap)
#endif
        for (int ss=row+ib;ss<row+ie;ss++){
          const double w=use_weight ? wx[ss-row]*wy[j] : 1.0;
          ap[ss]=apply(pk+ss);
          pap+=w*pk[ss]*ap[ss];
        }
      }
    };
    if (weighted) sum_pap(std::true_type{});
    else sum_pap(std::false_type{});
    mpi2d_io::check_mpi(MPI_Allreduce(MPI_IN_PLACE,&pap,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD),
                        "Hall CG p.Ap reduction failed.");
    if (!(pap > 0.0) || !std::isfinite(pap))
      mhd2d_io::abort_run("Nonpositive or nonfinite p.Ap in Hall electric-field CG.");
    const double alpha=rr/pap;
    if (!(alpha > 0.0) || !std::isfinite(alpha))
      mhd2d_io::abort_run("Invalid search step in Hall electric-field CG.");
    double rr_next=0.0;
    rnorm=0.0;
    const auto sum_rr_next=[&](auto use_weight){
      for (int j=jb;j<je;j++){
        const int row=nx*j;
#ifdef _OPENMP
#pragma omp simd reduction(+:rr_next,rnorm)
#endif
        for (int ss=row+ib;ss<row+ie;ss++){
          const double w=use_weight ? wx[ss-row]*wy[j] : 1.0;
          enew[ss]+=alpha*pk[ss];
          rk[ss]-=alpha*ap[ss];
          rr_next+=w*rk[ss]*rk[ss];
          rnorm+=w*std::abs(rk[ss]);
        }
      }
    };
    if (weighted) sum_rr_next(std::true_type{});
    else sum_rr_next(std::false_type{});
    sum_residual(rr_next,rnorm);
    if (!std::isfinite(rnorm) || !std::isfinite(rr_next))
      mhd2d_io::abort_run("Nonfinite residual in Hall electric-field CG.");
    if (rnorm <= tolerance) break;
    const double beta=rr_next/rr;
    if (!(beta > 0.0) || !std::isfinite(beta))
      mhd2d_io::abort_run("Invalid direction update in Hall electric-field CG.");
    for (int j=jb;j<je;j++){
      const int row=nx*j;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int ss=row+ib;ss<row+ie;ss++){
        pk[ss]=rk[ss]+beta*pk[ss];
      }
    }
    rr=rr_next;
  }

  bound_electric(enew);
  // Include the extra faces read by the fourth-order flux divergence and interpolation.
  for (int j=yoff-sty;j<top+2*sty;j++){
    int invalid=0;
#ifdef _OPENMP
#pragma omp simd reduction(|:invalid)
#endif
    for (int i=xoff-stx;i<right+2*stx;i++){
      const int ss=nx*j+i;
      delta[ss]=enew[ss]-field[stride*ss];
      // Negate the comparison to catch NaNs as well as infinities.
      invalid |= !(std::fabs(delta[ss]) <= std::numeric_limits<double>::max());
      field[stride*ss]=enew[ss];
    }
    if (invalid) mhd2d_io::abort_run("Nonfinite Hall electric-field correction.");
  }
}
