#include "grsstmhd2d_class.hpp"
#include "mhd2d_io.hpp"

#include <cerrno>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>

using namespace serial2d_io;

GRSSTMHD2D::GRSSTMHD2D()
{
  phi_g=new double[nd];
}

GRSSTMHD2D::~GRSSTMHD2D()
{
  delete[] phi_g;
}

void GRSSTMHD2D::setdt(int flg)
{
  if (flg){
    double vtmp=0.0,vmax=1.0;
    for (int j=yoff;j<ny-yoff;j++){
      for (int i=xoff;i<nx-xoff;i++){
        const int ss=nx*j+i;
        cx[ss]=0.5*(bx[ss]+bx[nx*j+(i+stxs[4])]);
        cy[ss]=0.5*(by[ss]+by[nx*(j+stys[5])+i]);
        GRSSTMHD2D::prmtv(ss);
        if (!std::isfinite(ro[ss]) || ro[ss] <= 0.0 ||
            !std::isfinite(pr[ss]) || pr[ss] <= 0.0){
          abort_run("GRSSTMHD2D requires finite, positive density and pressure in setdt().");
        }
        rsst_(ss);
        const double cs=v_snd(ss)*ixi[ss],ca=v_alf(ss);
        vtmp=std::sqrt(vx[ss]*vx[ss]+vy[ss]*vy[ss])+std::sqrt(cs*cs+ca*ca);
        if (!std::isfinite(vtmp)) abort_run("Nonfinite wave speed in setdt().");
        if (vtmp > vmax) vmax=vtmp;
      }
    }
    dt=cfl*dr/vmax;
  }
  initialize_dt();
}

void GRSSTMHD2D::dout_(int msg)
{
  MHD2D::dout_(msg);
  if (n != 0) return;

  const std::string path=output_path(fildir,"g_potential.dat");
  std::FILE *outfil=open_output(path,"wb");
  const std::size_t output_size=static_cast<std::size_t>(nd);
  errno=0;
  if (std::fwrite(phi_g,sizeof(*phi_g),output_size,outfil) != output_size){
    output_error("fwrite",path);
  }
  close_output(outfil,path);
}
