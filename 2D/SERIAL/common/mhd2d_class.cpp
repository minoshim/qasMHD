#include "mhd2d_class.hpp"
#include "mhd2d_io.hpp"

#include <cerrno>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <iomanip>
#include <sstream>
#include <string>

#ifndef MUSCL_LIMITER
#define MUSCL_LIMITER (0)
#endif

using namespace serial2d_io;

void MHD2D::setup_grid(double xmin_value, double xmax_value,
                       double ymin_value, double ymax_value,
                       double xshift, double yshift)
{
  xmin=xmin_value;
  xmax=xmax_value;
  ymin=ymin_value;
  ymax=ymax_value;
  dx=(xmax-xmin)/XMESH;
  dy=(ymax-ymin)/YMESH;
  dr=min(dx,dy);
  dt=cfl*dr; // Recalculated later by setdt().
  for (int i=0;i<nx;i++) x[i]=(i-xoff+xshift)*dx+xmin;
  for (int j=0;j<ny;j++) y[j]=(j-yoff+yshift)*dy+ymin;
}

void MHD2D::bound(double *val[], int nm, const int stxs[], const int dnxs[], const int stys[], const int dnys[])
{
  // Boundary condition
  for (int m=0;m<nm;m++){
    bc2d(val[m],nx,ny,xoff,yoff,stxs[m],dnxs[m],stys[m],dnys[m]);
  }
}

double MHD2D::max_wave_speed()
{
  const auto fast_speed=[this](int ss){ return vfast(ss); };
  return phi_g ? max_wave_speed_impl<true>(fast_speed) : max_wave_speed_impl<false>(fast_speed);
}

void MHD2D::setdt(int flg)
{
  // Set time step to meet CFL, if flg is set
  if (flg){
    dt=cfl*dr/max_wave_speed();
    limit_dissipation_dt();
  }
  initialize_dt();
}

void MHD2D::exec_(int flg)
{
  // Run simulation.
  // If flg=0, dt unchanged and output @ constant step
  // If flg=1, dt changed and output @ constant time

  initialize_dt();
  if (n == 0) dout_(0);
  
  clock_t stim=clock();
  while(flg ? (tim < tmax) : (n < nmax)){
    check_step();
    ++n;
    const double remaining=tmax-tim;
    const bool last_step=flg && dt >= remaining;
    const double dt_step=last_step ? remaining : dt;
    if (flg){
      tim=last_step ? tmax : tim+dt_step;
    } else{
      tim=(n == nmax) ? tmax : n*dt;
    }

    bound(val,nm,stxs,dnxs,stys,dnys);
    hall_subcycles(dt_step);
    ideal(dt_step);

    setdt(flg*(n % 2 == 0));
    
    if (flg ? (tim >= trec) : ((n % nrec) == 0)){
      cnt++;
      trec=(cnt+1)*dtrec;
      dout_(1);
    }
  }
  clock_t etim=clock();
  printf("CPU time = %f sec.\n",(double)(etim-stim)/CLOCKS_PER_SEC);

}

void MHD2D::dout_(int msg)
{
  // Output data
  const std::size_t output_size=static_cast<std::size_t>(nd);
  if (n == 0){
    std::string path=output_path(fildir,"params.dat");
    std::FILE *outfil=open_output(path,"w");
    if (std::fprintf(outfil,"%f\n",gam) < 0) output_error("fprintf",path);
    close_output(outfil,path);

    path=output_path(fildir,"offsets.dat");
    outfil=open_output(path,"w");
    if (std::fprintf(outfil,"%d %d\n",xoff,yoff) < 0) output_error("fprintf",path);
    close_output(outfil,path);

    path=output_path(fildir,"t.dat");
    outfil=open_output(path,"w");
    if (std::fprintf(outfil,"%f\n",tim) < 0) output_error("fprintf",path);
    close_output(outfil,path);

    path=output_path(fildir,"x.dat");
    outfil=open_output(path,"w");
    for (int i=0;i<nx;i++){
      if (std::fprintf(outfil,"%.12f\n",x[i]) < 0) output_error("fprintf",path);
    }
    close_output(outfil,path);

    path=output_path(fildir,"y.dat");
    outfil=open_output(path,"w");
    for (int i=0;i<ny;i++){
      if (std::fprintf(outfil,"%.12f\n",y[i]) < 0) output_error("fprintf",path);
    }
    close_output(outfil,path);
  } else{
    const std::string path=output_path(fildir,"t.dat");
    std::FILE *outfil=open_output(path,"a");
    if (std::fprintf(outfil,"%f\n",tim) < 0) output_error("fprintf",path);
    close_output(outfil,path);
  }

  std::ostringstream filename;
  filename << "outdat_" << std::setfill('0') << std::setw(5) << cnt << ".dat";
  const std::string path=output_path(fildir,filename.str());
  std::FILE *outfil=open_output(path,"wb");
  for (int i=0;i<nm;i++){
    if (std::fwrite(val[i],sizeof(*val[i]),output_size,outfil) != output_size){
      output_error("fwrite",path);
    }
  }
  close_output(outfil,path);
  if (msg){
    printf("Output data at t=%.4f (%d iterations).\n",tim,n);
  }

  if (n == 0 && phi_g != nullptr){
    const std::string potential_path=output_path(fildir,"g_potential.dat");
    std::FILE *potential_file=open_output(potential_path,"wb");
    errno=0;
    if (std::fwrite(phi_g,sizeof(*phi_g),output_size,potential_file) != output_size){
      output_error("fwrite",potential_path);
    }
    close_output(potential_file,potential_path);
  }
}

MHD2D::MHD2D()
{
  // constructor  
  x=new double[nx];
  y=new double[ny];
  ro=new double[nd];
  mx=new double[nd];
  my=new double[nd];
  mz=new double[nd];
  bx=new double[nd];
  by=new double[nd];
  bz=new double[nd];
  en=new double[nd];
  vx=new double[nd];
  vy=new double[nd];
  vz=new double[nd];
  pr=new double[nd];
  cx=new double[nd];
  cy=new double[nd];
  // In 2D, cell center Bz is identical to cell edge Bz.
  cz=bz;
  // Array of pointers for MHD variables.
  val[0]=ro;
  val[1]=mx;
  val[2]=my;
  val[3]=mz;
  val[4]=bx;
  val[5]=by;
  val[6]=bz;
  val[7]=en;
  // Staggered flag for ro,mx,my,mz,bx,by,bz,en.
  stxs[0]=0;
  stxs[1]=0;
  stxs[2]=0;
  stxs[3]=0;
  stxs[4]=1;
  stxs[5]=0;
  stxs[6]=0;
  stxs[7]=0;

  stys[0]=0;
  stys[1]=0;
  stys[2]=0;
  stys[3]=0;
  stys[4]=0;
  stys[5]=1;
  stys[6]=0;
  stys[7]=0;

  // Configure only the ODR=2 entry of the reconstruction table.
  // MUSCL_LIMITER is defined in each case's mymacros.hpp.
#if MUSCL_LIMITER == 1
  interpol[1]=muscl_mc_cal_flr;
#elif MUSCL_LIMITER == 2
  interpol[1]=muscl_vl_cal_flr;
#elif MUSCL_LIMITER == 3
  interpol[1]=muscl_kr_cal_flr;
#elif MUSCL_LIMITER == 4
  interpol[1]=muscl_skr4_cal_flr;
#else
  // Minmod is the default for an unspecified or unsupported selection.
  interpol[1]=muscl_mm_cal_flr;
#endif
}

MHD2D::~MHD2D()
{
  // destructor  
  delete[] x;
  delete[] y;
  delete[] ro;
  delete[] mx;
  delete[] my;
  delete[] mz;
  delete[] bx;
  delete[] by;
  delete[] bz;
  delete[] en;
  delete[] vx;
  delete[] vy;
  delete[] vz;
  delete[] pr;
  delete[] cx;
  delete[] cy;
}
