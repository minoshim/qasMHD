## Magnetic reconnection

In highly conducting plasma with antiparallel magnetic fields, dissipation of electric current causes rapid change of magnetic topology and the convertion of magnetic energy into kinetic and thermal energies, known as magnetic reconnection.<br>
The initial condition is the Harris equilibrium, *(&rho;,v<sub>x</sub>,v<sub>y</sub>,v<sub>z</sub>,B<sub>x</sub>,B<sub>y</sub>,B<sub>z</sub>)*=*(&rho;<sub>0</sub>/cosh<sup>2</sup>(y/&lambda;)+&rho;<sub>1</sub>,0,0,0,B<sub>0</sub>tanh(y/&lambda;),0,0)* where *&rho;<sub>0</sub>=B<sub>0</sub>=&lambda;=1,&rho;<sub>1</sub>=0.2*, and *-4<y<4*.<br>
The pressure is determined from the pressure balance *(P+B<sup>2</sup>/2=const)* and the plasma beta at the upstream region *(|y|>>&lambda;)* is 0.2.<br>
The reconnection is triggered by adding a magnetic perturbation around the center.

### Out-of-plane current

The resistivity profile influences the shape of the current sheet. Uniform resistivity tends to produce an elongated Sweet–Parker sheet. Here, both the kinematic viscosity and the resistivity decrease as exp(−r/λ), where r = √(x² + y²), as set in `dmhd2d_init_.cpp`.

At `t=90`, the colors show the out-of-plane current density `jz` calculated from the CT face fields. White lines trace the in-plane magnetic field. The right half of the domain shows the two branches of a Petschek-like current sheet.

![Out-of-plane current density and magnetic field lines at t = 90](../../imgs/MRX/Figure_1.png)

This SERIAL run used a 1024 × 128 grid, LHLLD (`RMN=2`), MUSCL with Minmod (`ODR=2`, `MUSCL_LIMITER=0`), `R_K=3`, `CTW=1`, `CFL=0.4`, `REV=REM=200`, and `RANDOM=0`. It used GCC 16.2.0 (C++17, `-O2`) and `OMP_NUM_THREADS=2`.

To end at exactly `t=90`, set `N_OUT=18` and keep `DTREC=5` in `mymacros.hpp`. Rebuild, run, and select output index `18` in `batch.py`. Use the following commands in the same Python session.

```python
plt2d.image(xjz, yjz, jz, figsize=(8, 4), xmin=0, xmax=32, ymin=-4, ymax=4,
            xlabel="x", ylabel="y", title=f"t={t[sst]:.4f}")
plt.streamplot(x, y, bx, by, color="white", density=1.5, linewidth=1.0, arrowsize=0.7)
plt.show()
```

### Serial configuration

The Makefile selects the shared `DMHD2D` implementation in `../common/` with `DISSIPATION := 1`. `dmhd2d_init_.cpp` defines both the initial state and `DMHD2D::setdc()`, where the viscosity and resistivity profiles are configured. `REV` and `REM` in `mymacros.hpp` set their normalization. The timestep accounts for both the MHD and diffusion limits. Each Runge–Kutta stage advances the ideal, viscous, and resistive fluxes together.

Edit `mhd2d_paras.cpp` for `setup_grid()` and boundary conditions. The magnetic perturbation remains active with `RANDOM=0`; `RANDOM=1` additionally enables velocity noise through `rand_noise_mt()`. For reproducibility, replace the time-based `seed` in `dmhd2d_init_.cpp` with a fixed value.

See the [serial build and visualization instructions](../README.md). Build with `make` in this directory; objects are kept in `build/`, the executable is `a.out`, and results are written to `dat/`.

## License

This project is licensed under the GNU General Public License v3.0 - see the [license](../../../license/COPYING) file for details.
