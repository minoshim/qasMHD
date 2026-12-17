#ifndef _MHD_FUNC_H_
#define _MHD_FUNC_H_

#include "common_func.h"

inline double mhd_ieos(double ro, double vx, double vy, double vz,
                       double bx, double by, double bz, double en,
                       double gamma)
/* Equation of State for Ideal MHD */
{
  double v2,b2,pr;
  v2=vx*vx+vy*vy+vz*vz;
  b2=bx*bx+by*by+bz*bz;
  pr=(gamma-1)*(en-0.5*(ro*v2+b2));
  return pr;
}

inline double mhd_energy(double ro, double vx, double vy, double vz,
                         double bx, double by, double bz, double pr,
                         double gamma)
/* Calculate MHD total energy */
{
  double v2,b2,en;
  v2=vx*vx+vy*vy+vz*vz;
  b2=bx*bx+by*by+bz*bz;
  en=pr/(gamma-1)+0.5*(ro*v2+b2);
  return en;
}

inline void mhd_prmtv(double ro, double mx, double my, double mz,
                      double bx, double by, double bz, double en,
                      double *vx, double *vy, double *vz, double *pr,
                      double gamma)
/* Calculate MHD primitive variables */
{
  double iro;
  iro=1.0/ro;
  (*vx)=mx*iro;
  (*vy)=my*iro;
  (*vz)=mz*iro;
  (*pr)=mhd_ieos(ro,*vx,*vy,*vz,bx,by,bz,en,gamma);
}

inline void mhd_cnsvt(double ro, double vx, double vy, double vz,
                      double bx, double by, double bz, double pr,
                      double *mx, double *my, double *mz, double *en,
                      double gamma)
/* Calculate MHD conservative variables */
{
  (*mx)=ro*vx;
  (*my)=ro*vy;
  (*mz)=ro*vz;
  (*en)=mhd_energy(ro,vx,vy,vz,bx,by,bz,pr,gamma);
}

/* Weight for CUCT (Minoshima+19, Eq. (42)) */
/* ro,vx,vy @ cell center, bx and by @ cell face */
/* xoffset and yoffset are (1,nx) for x-y plane, (nx,nx*ny) for y-z plane, (nx*ny,1) for z-x plane */
double mhd_cuct_weight(const double *ro, const double *vx, const double *vy,
		       const double *bx, const double *by,
		       int xoffset, int yoffset);

/* Resistive E-field (eta*j) @ CT grid */
/* B are defined @ Bx(i-1/2,j,k), By(i,j-1/2,k), Bz(i,j,k-1/2) */
/* E are defined @ Ex(i,j-1/2,k-1/2), Ey(i-1/2,j,k-1/2), Ez(i-1/2,j-1/2,k) */
/* eta is resistivity defined @ cell center (i,j,k) */
/* idx=1.0/dx */
/* xoffset=1, yoffset=nx (or 0 in 1D), zoffset=nx*ny (or 0 in 2D) */
void mhd_ct_eres(const double *bx, const double *by, const double *bz,
		 const double *eta,
		 double idx, double idy, double idz,
		 int xoffset, int yoffset, int zoffset,
		 double (*func_df)(const double *f),
		 double *ex, double *ey, double *ez);

/* MHD left and right states at cell interface */
/* offset should be 1 (in x), nx (in y), nx*ny (in z) */
/* func_lr = interpolation function */
void mhd_lrstate(const double *ro, const double *vx, const double *vy, const double *vz,
		 const double *by, const double *bz, const double *pr,
		 double bx, double gamma, int offset,
		 void (*func_lr)(const double*, double*, double*),
		 double *vl, double *vr);

/* MHD left and right states at cell interface */
// Primitive variable reconstruction
/* offset should be 1 (in x), nx (in y), nx*ny (in z) */
/* func_lr = interpolation function */
void mhd_lr_prmtv(const double *ro, const double *vx, const double *vy, const double *vz,
		  const double *by, const double *bz, const double *pr,
		  double bx, double gamma, int offset,
		  void (*func_lr)(const double*, double*, double*),
		  double *vl, double *vr);

inline void mhd_lr_fb(const double *vx, const double *vy, const double *bx, const double *by,
                      int offset,
                      void (*func_lr)(const double*, double*, double*),
                      double *vl, double *vr)
/* Calculate left and right state of numerical flux of B, by*vx-bx*vy, required for CUCT  */
/* Bx @ cell face, By @ cell center */
/* offset should be 1 (in x), nx (in y), nx*ny (in z) */
{
  const int ns=5;		/* Number of stencil */
  int sm2,sm1,ss0,sp1,sp2;
  sm2=-2*offset;
  sm1=-1*offset;
  ss0=0;
  sp1=+1*offset;
  sp2=+2*offset;
  double vxs[ns]={vx[sm2],vx[sm1],vx[ss0],vx[sp1],vx[sp2]};
  double vys[ns]={vy[sm2],vy[sm1],vy[ss0],vy[sp1],vy[sp2]};
  double bxs[ns]={bx[sm2],bx[sm1],bx[ss0],bx[sp1],bx[sp2]};
  double bys[ns]={by[sm2],by[sm1],by[ss0],by[sp1],by[sp2]};
  double val[ns]={bys[0]*vxs[0],bys[1]*vxs[1],bys[2]*vxs[2],bys[3]*vxs[3],bys[4]*vxs[4]};
  double fl[2],fr[2];
  func_lr(&val[ns/2],&fl[0],&fr[0]);
  func_lr(&vys[ns/2],&fl[1],&fr[1]);
  (*vl)=fl[0]-bxs[ns/2+1]*fl[1];
  (*vr)=fr[0]-bxs[ns/2+0]*fr[1];
}

inline void mhd_lr_single(const double *f, int offset,
                          void (*func_lr)(const double*, double*, double*),
                          double *vl, double *vr)
/* Calculate left and right state of single variable  */
/* offset should be 1 (in x), nx (in y), nx*ny (in z) */
{
  const int ns=5;		/* Number of stencil */
  int sm2,sm1,ss0,sp1,sp2;
  sm2=-2*offset;
  sm1=-1*offset;
  ss0=0;
  sp1=+1*offset;
  sp2=+2*offset;
  double val[ns]={f[sm2],f[sm1],f[ss0],f[sp1],f[sp2]};
  func_lr(&val[ns/2],vl,vr);
}

inline void mhd_updt1d(double *val, double val0, const double *fx,
                       double dtdx, const double rk_fac[2], int xoffset,
                       double (*func_df)(const double*))
/* Update 1D MHD variables */
{
  int sm1,ss0,sp1,sp2;
  sm1=-1*xoffset;
  ss0=0;
  sp1=+1*xoffset;
  sp2=+2*xoffset;
  double valx[4]={fx[sm1],fx[ss0],fx[sp1],fx[sp2]};
  double du=func_df(&valx[1]);
  rk_updt(val,val0,-dtdx*du,rk_fac[0],rk_fac[1]);
}

inline void mhd_updt2d(double *val, double val0,
                       const double *fx, const double *fy,
                       double dtdx, double dtdy, const double rk_fac[2],
                       int xoffset, int yoffset,
                       double (*func_df)(const double*))
/* Update 2D MHD variables @ cell center */
{
  int sim,si0,sip,sip2;
  int sjm,sj0,sjp,sjp2;
  sim=-xoffset;
  si0=0;
  sip=+xoffset;
  sip2=2*xoffset;
  sjm=-yoffset;
  sj0=0;
  sjp=+yoffset;
  sjp2=2*yoffset;
  double du[2];
  /* dF/dx */
  double valx[4]={fx[sim],fx[si0],fx[sip],fx[sip2]};
  du[0]=func_df(&valx[1]);
  /* dG/dy */
  double valy[4]={fy[sjm],fy[sj0],fy[sjp],fy[sjp2]};
  du[1]=func_df(&valy[1]);

  rk_updt(val,val0,(-dtdx*du[0]-dtdy*du[1]),rk_fac[0],rk_fac[1]);
}

inline void mhd_updt3d(double *val, double val0,
                       const double *fx, const double *fy, const double *fz,
                       double dtdx, double dtdy, double dtdz, const double rk_fac[2],
                       int xoffset, int yoffset, int zoffset,
                       double (*func_df)(const double*))
/* Update 3D MHD variables @ cell center */
{
  int sim,si0,sip,sip2;
  int sjm,sj0,sjp,sjp2;
  int skm,sk0,skp,skp2;
  sim=-xoffset;
  si0=0;
  sip=+xoffset;
  sip2=2*xoffset;
  sjm=-yoffset;
  sj0=0;
  sjp=+yoffset;
  sjp2=2*yoffset;
  skm=-zoffset;
  sk0=0;
  skp=+zoffset;
  skp2=2*zoffset;
  double du[3];
  /* dF/dx */
  double valx[4]={fx[sim],fx[si0],fx[sip],fx[sip2]};
  du[0]=func_df(&valx[1]);
  /* dG/dy */
  double valy[4]={fy[sjm],fy[sj0],fy[sjp],fy[sjp2]};
  du[1]=func_df(&valy[1]);
  /* dH/dz */
  double valz[4]={fz[skm],fz[sk0],fz[skp],fz[skp2]};
  du[2]=func_df(&valz[1]);

  rk_updt(val,val0,(-dtdx*du[0]-dtdy*du[1]-dtdz*du[2]),rk_fac[0],rk_fac[1]);
}

inline void mhd_updt2d_ctb(double *val, double val0, const double *ez,
                           double dtdy, const double rk_fac[2], int offset,
                           double (*func_df)(const double*))
/* Update 2D MHD B @ cell face (bx or by) by CT method */
/* dtdy should include the direction. For exsample, it is negative when val=by */
{
  int sm1,ss0,sp1,sp2;
  sm1=-1*offset;
  ss0=0;
  sp1=+1*offset;
  sp2=+2*offset;
  double ezs[4]={ez[sm1],ez[ss0],ez[sp1],ez[sp2]};
  double du=func_df(&ezs[1]);
  rk_updt(val,val0,-dtdy*du,rk_fac[0],rk_fac[1]);
}

inline void mhd_updt3d_ctb(double *bx, double bx0, const double *ey, const double *ez,
                           double dtdy, double dtdz, const double rk_fac[2],
                           int yoffset, int zoffset,
                           double (*func_df)(const double*))
/* Update 3D MHD Bx @ cell face by CT method */
/* yoffset and zoffset are nx and nx*ny */
{
  int sjm1,sj00,sjp1,sjp2;
  int skm1,sk00,skp1,skp2;
  sjm1=-1*yoffset;
  sj00=0;
  sjp1=+1*yoffset;
  sjp2=+2*yoffset;
  skm1=-1*zoffset;
  sk00=0;
  skp1=+1*zoffset;
  skp2=+2*zoffset;
  double eys[4]={ey[skm1],ey[sk00],ey[skp1],ey[skp2]};
  double ezs[4]={ez[sjm1],ez[sj00],ez[sjp1],ez[sjp2]};
  double du[2];
  du[0]=+func_df(&ezs[1]);
  du[1]=-func_df(&eys[1]);
  rk_updt(bx,bx0,-dtdy*du[0]-dtdz*du[1],rk_fac[0],rk_fac[1]);
}

#endif
