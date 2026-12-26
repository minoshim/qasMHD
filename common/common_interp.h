#ifndef _COMMON_INTERP_H_
#define _COMMON_INTERP_H_

#include <cmath>
#include <limits>
#include "common_func.h"

/* Central interpolation */
/* f = address @ i-1/2, Return = value @ i */
inline double cal_fcen_2nd(const double *f) /* 2nd order */
{
  return(0.5*(f[0]+f[1]));
}
inline double cal_fcen_4th(const double *f) /* 4th order */
{
  return(0.0625*(18.0*cal_fcen_2nd(f)-(f[-1]+f[2])));
}

/* Central difference */
/* f = address @ i-1/2, Return = 1st derivative @ i */
inline double cal_df_2nd(const double *f) /* 2nd order */
{
  return(f[1]-f[0]);
}
inline double cal_df_4th(const double *f) /* 4th order */
{
  return((27.0*(f[1]-f[0])-(f[2]-f[-1]))/24.0);
}

/* 2nd central difference */
/* f = address @ i, Return = 2nd derivative @ i */
inline double cal_d2f_2nd(const double *f) /* 2nd order */
{
  return ( (f[1]+f[-1])-2.0*f[0] );
}
inline double cal_d2f_4th(const double *f) /* 4th order */
{
  return ( (-(f[2]+f[-2])+16.0*(f[1]+f[-1])-30.0*f[0])/12.0 );
}

/* Rotation of cell-center variables with 2nd order accuracy */
/* cx,cy @ i,j. Return = (dcy/dx-dcx/dy) @ i,j  */
inline double rotc(const double *cx, const double *cy, double idx, double idy, int xoffset, int yoffset)
{
  // rotC, where C is cell-center quantity
  return 0.5*((cy[+xoffset]-cy[-xoffset])*idx-(cx[+yoffset]-cx[-yoffset])*idy);
}

/* Fourth-order cell-centered curl from centered curls at spacings h and 2h. */
inline double rotc_4th(const double *cx, const double *cy, double idx, double idy, int xoffset, int yoffset)
{
  const double fine=rotc(cx,cy,idx,idy,xoffset,yoffset);
  const double coarse=rotc(cx,cy,0.5*idx,0.5*idy,2*xoffset,2*yoffset);
  return (4.0*fine-coarse)/3.0;
}

/* Linear interpolation */
/* f = address @ i, *fl = left state @ i+1/2, *fr = Right state @i-1/2 */
inline void cal_flr_1st(const double *f, double *fl, double *fr) /* 1st order */
{
  (*fl)=f[0];
  (*fr)=f[0];
}
inline void cal_flr_2nd(const double *f, double *fl, double *fr) /* 2nd order  */
{
  /* (*fl)=0.25*(-f[-1]+4.0*f[0]+f[+1]); */
  /* (*fr)=0.25*(-f[+1]+4.0*f[0]+f[-1]); */
  (*fl)=(-f[-1]+5.0*f[0]+2.0*f[+1])/6.0;
  (*fr)=(-f[+1]+5.0*f[0]+2.0*f[-1])/6.0;
}
inline void cal_flr_3rd(const double *f, double *fl, double *fr) /* 3rd order */
{
  (*fl)=0.125*(-f[-1]+6.0*f[0]+3.0*f[+1]);
  (*fr)=0.125*(-f[+1]+6.0*f[0]+3.0*f[-1]);
}
inline void cal_flr_4th(const double *f, double *fl, double *fr) /* 4th order */
{
  (*fl)=0.003125*(9.0*f[-2]-56.0*f[-1]+234.0*f[0]+144.0*f[+1]-11.0*f[+2]);
  (*fr)=0.003125*(9.0*f[+2]-56.0*f[+1]+234.0*f[0]+144.0*f[-1]-11.0*f[-2]);
}

/* MUSCL routines */
/* f = address @ i, *fl = left state @ i+1/2, *fr = Right state @i-1/2 */
inline void muscl_mm_cal_flr(const double *f, double *fl, double *fr) /* MinMod */
{
  double df=0.5*minmod(f[0]-f[-1],f[+1]-f[0]);
  (*fl)=f[0]+df;
  (*fr)=f[0]-df;
}
inline void muscl_mc_cal_flr(const double *f, double *fl, double *fr) /* MC */
{
  double alpha=2.0;
  double df=0.5*minmod(alpha*minmod(f[0]-f[-1],f[+1]-f[0]),0.5*(f[+1]-f[-1]));
  (*fl)=f[0]+df;
  (*fr)=f[0]-df;
}
inline void muscl_vl_cal_flr(const double *f, double *fl, double *fr) /* van Leer */
{
  const double df1=f[0]-f[-1];
  const double df2=f[+1]-f[0];
  const double prod=df1*df2;
  // Same-sign slopes give the sign of the sum. Keep the divisor positive even at extrema.
  const double num=prod>0.0 ? std::copysign(prod,df1) : 0.0;
  const double den=max(std::abs(df1+df2),std::numeric_limits<double>::min());
  const double df=num/den;
  (*fl)=f[0]+df;
  (*fr)=f[0]-df;
}
inline void muscl_kr_cal_flr(const double *f, double *fl, double *fr) /* Koren */
{
  double df1=2.0*(f[0]-f[-1]);
  double df2=2.0*(f[+1]-f[0]);
  double dfl=0.5*minmod3(df1,df2,(0.5*df1+df2)/3.0);
  double dfr=0.5*minmod3(df1,df2,(df1+0.5*df2)/3.0);
  (*fl)=f[0]+dfl;
  (*fr)=f[0]-dfr;
}

inline void muscl_skr4_cal_flr(const double *f, double *fl, double *fr) /* Smooth koren-type */
{
  const double df1=f[0]-f[-1];
  const double df2=f[+1]-f[0];

  // Zero the slope at extrema and keep the division safe on flat stencils.
  const bool flat=(df1*df2 <= 0.0);
  const double a=std::abs(df1),b=std::abs(df2);
  const bool sw=(b<=a);
  const double df=flat ? 0.0 : (sw ? df2 : df1);
  const double r=std::abs(df)/max(max(a,b),std::numeric_limits<double>::min());

  const double num1=1.0+r*(6.0+r*(-4.0+r*3.0));
  const double den1=1.0+r*(6.0+r*(6.0+r*(-4.0+r*3.0)));

  const double num2=3.0+r*(-4.0+r*(6.0+r));
  const double den2=3.0+r*(-4.0+r*(6.0+r*(6.0+r)));

  const double d1=df*(num1/den1);
  const double d2=df*(num2/den2);

  const double dl=sw ? d1 : d2;
  const double dr=sw ? d2 : d1;
  (*fl)=f[0]+dl;
  (*fr)=f[0]-dr;
}

/* WCNS routines */
/* f = address @ i, *fl = left state @ i+1/2, *fr = Right state @i-1/2 */
void wcns3_cal_flr(const double *f, double *fl, double *fr); /* 3rd order WCNS (Minoshima+19) */
void wcns4_cal_flr(const double *f, double *fl, double *fr); /* 4th order WCNS (Minoshima+19) */

#endif
