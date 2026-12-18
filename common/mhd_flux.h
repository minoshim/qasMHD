#ifndef _MHD_FLUX_H_
#define _MHD_FLUX_H_

/* MLAU solver (Minoshima+2020) */
void calc_flux_mlau(double rol, double vnl, double vtl, double vul, double btl, double bul, double prl,
		    double ror, double vnr, double vtr, double vur, double btr, double bur, double prr,
		    double bnc, double gamma, const double *dv,
		    double *fro, double *fmn, double *fmt, double *fmu, double *fbt, double *fbu, double *fen);

/* Roe solver */
void calc_flux_roe(double rol, double vnl, double vtl, double vul, double btl, double bul, double prl,
		   double ror, double vnr, double vtr, double vur, double btr, double bur, double prr,
		   double bnc, double gamma, const double *dv,
		   double *fro, double *fmn, double *fmt, double *fmu, double *fbt, double *fbu, double *fen);

/* HLLD solver (Miyoshi+2005) */
void calc_flux_hlld(double rol, double vnl, double vtl, double vul, double btl, double bul, double prl,
		    double ror, double vnr, double vtr, double vur, double btr, double bur, double prr,
		    double bnc, double gamma, const double *dv,
		    double *fro, double *fmn, double *fmt, double *fmu, double *fbt, double *fbu, double *fen);

/* LHLLD solver (Minoshima+2021) */
void calc_flux_lhlld(double rol, double vnl, double vtl, double vul, double btl, double bul, double prl,
		     double ror, double vnr, double vtr, double vur, double btr, double bur, double prr,
		     double bnc, double gamma, const double *dv,
		     double *fro, double *fmn, double *fmt, double *fmu, double *fbt, double *fbu, double *fen);

/* HLLD solver with RSST */
void rsst_flux_hlld(double rol, double vnl, double vtl, double vul, double btl, double bul, double prl, double ixil,
		    double ror, double vnr, double vtr, double vur, double btr, double bur, double prr, double ixir,
		    double bnc, double gamma, const double *dv,
		    double *fro, double *fmn, double *fmt, double *fmu, double *fbt, double *fbu, double *fen);

/* LHLLD solver with RSST */
void rsst_flux_lhlld(double rol, double vnl, double vtl, double vul, double btl, double bul, double prl, double ixil,
		     double ror, double vnr, double vtr, double vur, double btr, double bur, double prr, double ixir,
		     double bnc, double gamma, const double *dv,
		     double *fro, double *fmn, double *fmt, double *fmu, double *fbt, double *fbu, double *fen);

/* Viscous flux */
/* v{x,y,z} are defined @ cell center (i,j,k) */
/* rnu = viscosity coefficient (ro*nu) at the interface i-1/2, idx=1.0/dx */
/* xoffset=1, yoffset=nx (or 0 in 1D), zoffset=nx*ny (or 0 in 2D) */
/* fmx,fmy,fmz,fen: output fluxes at the interface for momentum and energy */
/* DerivY and DerivZ enable transverse derivatives along the local y and z axes. */
template<bool DerivY=true, bool DerivZ=true>
inline void calc_flux_viscous(const double *vx, const double *vy, const double *vz,
                              double rnu, double idx, double idy, double idz,
                              int xoffset, int yoffset, int zoffset,
                              double (*func_fc)(const double *f),
                              double (*func_df)(const double *f),
                              double *fmx, double *fmy, double *fmz, double *fen)
{
  int ss[4]={-2*xoffset,-xoffset,0,+xoffset}; /* i-2,i-1,i,i+1 */
  double c2=2./3.,c4=4./3.;

  double vxi[4]={vx[ss[0]],vx[ss[1]],vx[ss[2]],vx[ss[3]]};
  double vyi[4]={vy[ss[0]],vy[ss[1]],vy[ss[2]],vy[ss[3]]};
  double vzi[4]={vz[ss[0]],vz[ss[1]],vz[ss[2]],vz[ss[3]]};
  double vx0=func_fc(&vxi[1]); /* vx @ i-1/2 */
  double vy0=func_fc(&vyi[1]); /* vy @ i-1/2 */
  double vz0=func_fc(&vzi[1]); /* vz @ i-1/2 */
  double dvxdx=func_df(&vxi[1])*idx; /* dvx/dx @ i-1/2 */
  double dvydx=func_df(&vyi[1])*idx; /* dvy/dx @ i-1/2 */
  double dvzdx=func_df(&vzi[1])*idx; /* dvz/dx @ i-1/2 */

  double dv[4];
  /* 2nd order difference in orthogonal direction for simplicity */
  double dvxdy=0.0,dvydy=0.0,dvxdz=0.0,dvzdz=0.0;
  if constexpr (DerivY){
    dv[0]=0.5*(vx[ss[0]+yoffset]-vx[ss[0]-yoffset]);
    dv[1]=0.5*(vx[ss[1]+yoffset]-vx[ss[1]-yoffset]);
    dv[2]=0.5*(vx[ss[2]+yoffset]-vx[ss[2]-yoffset]);
    dv[3]=0.5*(vx[ss[3]+yoffset]-vx[ss[3]-yoffset]);
    dvxdy=func_fc(&dv[1])*idy; /* dvx/dy @ i-1/2 */
    dv[0]=0.5*(vy[ss[0]+yoffset]-vy[ss[0]-yoffset]);
    dv[1]=0.5*(vy[ss[1]+yoffset]-vy[ss[1]-yoffset]);
    dv[2]=0.5*(vy[ss[2]+yoffset]-vy[ss[2]-yoffset]);
    dv[3]=0.5*(vy[ss[3]+yoffset]-vy[ss[3]-yoffset]);
    dvydy=func_fc(&dv[1])*idy; /* dvy/dy @ i-1/2 */
  }
  if constexpr (DerivZ){
    dv[0]=0.5*(vx[ss[0]+zoffset]-vx[ss[0]-zoffset]);
    dv[1]=0.5*(vx[ss[1]+zoffset]-vx[ss[1]-zoffset]);
    dv[2]=0.5*(vx[ss[2]+zoffset]-vx[ss[2]-zoffset]);
    dv[3]=0.5*(vx[ss[3]+zoffset]-vx[ss[3]-zoffset]);
    dvxdz=func_fc(&dv[1])*idz; /* dvx/dz @ i-1/2 */
    dv[0]=0.5*(vz[ss[0]+zoffset]-vz[ss[0]-zoffset]);
    dv[1]=0.5*(vz[ss[1]+zoffset]-vz[ss[1]-zoffset]);
    dv[2]=0.5*(vz[ss[2]+zoffset]-vz[ss[2]-zoffset]);
    dv[3]=0.5*(vz[ss[3]+zoffset]-vz[ss[3]-zoffset]);
    dvzdz=func_fc(&dv[1])*idz; /* dvz/dz @ i-1/2 */
  }

  *fmx=-rnu*(c4*dvxdx-c2*(dvydy+dvzdz));
  *fmy=-rnu*(dvydx+dvxdy);
  *fmz=-rnu*(dvzdx+dvxdz);
  *fen=(*fmx)*vx0+(*fmy)*vy0+(*fmz)*vz0;
}

/* Resistive flux for CT grid spacing */
/* B are defined @ By(i,j-1/2,k), Bz(i,j,k-1/2) */
/* E are defined @ Ey(i-1/2,j,k-1/2), Ez(i-1/2,j-1/2,k), prepared through MHD_CT_ERES */
/* xoffset=1, yoffset=nx (or 0 in 1D), zoffset=nx*ny (or 0 in 2D) */
/* fby,fbz,fen: output fluxes at the interface for B and energy */
inline void calc_flux_resistive(const double *by, const double *bz, const double *ey, const double *ez,
                                int xoffset, int yoffset, int zoffset,
                                double (*func_fc)(const double *f),
                                double *fby, double *fbz, double *fen)
{
  int ss[4]={-2*xoffset,-xoffset,0,+xoffset}; /* i-2,i-1,i,i+1 */
  /* 2nd order average in orthogonal direction for simplicity */
  double ey0=0.5*(ey[0]+ey[zoffset]); /* i-1/2,j,k */
  double ez0=0.5*(ez[0]+ez[yoffset]); /* i-1/2,j,k */
  double byi[4]={0.5*(by[ss[0]]+by[ss[0]+yoffset]),
		 0.5*(by[ss[1]]+by[ss[1]+yoffset]),
		 0.5*(by[ss[2]]+by[ss[2]+yoffset]),
		 0.5*(by[ss[3]]+by[ss[3]+yoffset])}; /* (i-2..i+1),j,k */
  double bzi[4]={0.5*(bz[ss[0]]+bz[ss[0]+zoffset]),
		 0.5*(bz[ss[1]]+bz[ss[1]+zoffset]),
		 0.5*(bz[ss[2]]+bz[ss[2]+zoffset]),
		 0.5*(bz[ss[3]]+bz[ss[3]+zoffset])}; /* (i-2..i+1),j,k */
  double by0=func_fc(&byi[1]);			     /* i-1/2,j,k */
  double bz0=func_fc(&bzi[1]);			     /* i-1/2,j,k */
  *fby=-ez0;					     /* Not used for CT-By */
  *fbz=+ey0;					     /* Not used for CT-Bz */
  *fen=ey0*bz0-ez0*by0;
}

/* Lax-Friedrichs solver for Hall term */
inline void calc_flux_hall_lf(double rol, double vnl, double vtl, double vul, double btl, double bul, double enl,
                              double ror, double vnr, double vtr, double vur, double btr, double bur, double enr,
                              double bnc, double smax,
                              double *fbt, double *fbu, double *fen)
/* rol,vnl,vtl,vul,btl,bul,enl: input variables at the left side. v is Hall velocity -j/nec*/
/* ror,vnr,vtr,vur,btr,bur,enr: input variables at the right side */
/* bnc: input normal magnetic field at the interface */
/* smax: Maximum velocity */
/* fbt,fbu,fen: output LF fluxes at the interface*/
{
  /* Variables at the left-face */
  double pml=0.5*(bnc*bnc+btl*btl+bul*bul);
  double vbl=vnl*bnc+vtl*btl+vul*bul;
  /* Variables at the right-face */
  double pmr=0.5*(bnc*bnc+btr*btr+bur*bur);
  double vbr=vnr*bnc+vtr*btr+vur*bur;
  /* Fluxes at the left-face */
  double fbtl=btl*vnl-bnc*vtl;
  double fbul=bul*vnl-bnc*vul;
  double fenl=2.0*pml*vnl-bnc*vbl;
  /* Fluxes at the right-face */
  double fbtr=btr*vnr-bnc*vtr;
  double fbur=bur*vnr-bnc*vur;
  double fenr=2.0*pmr*vnr-bnc*vbr;
  /* LF fluxes */
  *fbt=0.5*(fbtl+fbtr-smax*(btr-btl));
  *fbu=0.5*(fbul+fbur-smax*(bur-bul));
  *fen=0.5*(fenl+fenr-smax*(pmr-pml));
}
#endif
