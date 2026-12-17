#include "common_interp.h"

/* WCNS routines */
/* f = address @ i, *fl = left state @ i+1/2, *fr = Right state @i-1/2 */
void wcns3_cal_flr(const double *f, double *fl, double *fr)
/* 3rd order WCNS interpolation (Minoshima+19) */
{
  double is[2],w[2],c[2];
  double eps=1e-40,c1,tau3;

  /* Smoothness indicator */
  c1=f[-1]-f[0];
  is[0]=c1*c1;
  c1=f[+1]-f[0];
  is[1]=c1*c1;

  /* Yamaleev+ 09 */
  tau3=f[+1]-2.0*f[0]+f[-1];
  tau3=tau3*tau3;

  is[0]=(1.0+tau3/(is[0]+eps));
  is[1]=(1.0+tau3/(is[1]+eps));

  /* Linear weight (3rd order) */
  c[0]=0.25;
  c[1]=0.75;

  /* Left-side value at 1.5 */
  w[0]=c[0]*is[0];
  w[1]=c[1]*is[1];
  w[0]/=(w[0]+w[1]);
  w[1]=1.0-w[0];
  *fl=0.5*(w[0]*(-f[-1]+3.0*f[0])+w[1]*(f[0]+f[+1]));

  /* Right-side value at 0.5 */
  w[0]=c[1]*is[0];
  w[1]=c[0]*is[1];
  w[0]/=(w[0]+w[1]);
  w[1]=1.0-w[0];
  *fr=0.5*(w[1]*(-f[+1]+3.0*f[0])+w[0]*(f[0]+f[-1]));
}
void wcns4_cal_flr(const double *f, double *fl, double *fr)
/* 4th order WCNS interpolation (Minoshima+19) */
{
  double is[3],w[3],c[3];
  double eps=1e-40,c1,c2,denom;

  /* Smoothness indicator */
  c1=f[-2]-4.0*f[-1]+3.0*f[0];
  c2=f[-2]-2.0*f[-1]+f[0];
  is[0]=(13./12.)*c2*c2+0.25*c1*c1;
  c1=f[-1]-f[+1];
  c2=f[-1]-2.0*f[0]+f[+1];
  is[1]=(13./12.)*c2*c2+0.25*c1*c1;
  c1=f[+2]-4.0*f[+1]+3.0*f[0];
  c2=f[+2]-2.0*f[+1]+f[0];
  is[2]=(13./12.)*c2*c2+0.25*c1*c1;
  is[0]=1.0/(is[0]*is[0]+eps);
  is[1]=1.0/(is[1]*is[1]+eps);
  is[2]=1.0/(is[2]*is[2]+eps);

  /* Linear weight, achieving 5th order of dfdx=(27*(fi+1/2-fi-1/2)-(fi+3/2-fi-3/2))/24 */
  c[0]=0.075;
  c[1]=0.650;
  c[2]=0.275;

  /* Left-side value at 2.5 */
  w[0]=c[0]*is[0];
  w[1]=c[1]*is[1];
  w[2]=c[2]*is[2];
  denom=1.0/(w[0]+w[1]+w[2]);
  w[0]*=denom;
  w[1]*=denom;
  w[2]=1.0-w[0]-w[1];
  *fl=0.125*(+w[0]*(3.0*f[-2]-10.0*f[-1]+15.0*f[0])
	     +w[1]*(-f[-1]+6.0*f[0]+3.0*f[+1])
	     +w[2]*(+3.0*f[0]+6.0*f[+1]-f[+2]));

  /* Right-side value at 1.5 */
  w[0]=c[2]*is[0];
  w[1]=c[1]*is[1];
  w[2]=c[0]*is[2];
  denom=1.0/(w[0]+w[1]+w[2]);
  w[0]*=denom;
  w[1]*=denom;
  w[2]=1.0-w[0]-w[1];
  *fr=0.125*(+w[2]*(3.0*f[+2]-10.0*f[+1]+15.0*f[0])
	     +w[1]*(-f[+1]+6.0*f[0]+3.0*f[-1])
	     +w[0]*(+3.0*f[0]+6.0*f[-1]-f[-2]));
}
