## Magnetic reconnection

In highly conducting plasma with antiparallel magnetic fields, dissipation of electric current causes rapid change of magnetic topology and the convertion of magnetic energy into kinetic and thermal energies, known as magnetic reconnection.<br>
The initial condition is the Harris equilibrium, *(&rho;,v<sub>x</sub>,v<sub>y</sub>,v<sub>z</sub>,B<sub>x</sub>,B<sub>y</sub>,B<sub>z</sub>)*=*(&rho;<sub>0</sub>/cosh<sup>2</sup>(y/&lambda;)+&rho;<sub>1</sub>,0,0,0,B<sub>0</sub>tanh(y/&lambda;),0,0)* where *&rho;<sub>0</sub>=B<sub>0</sub>=&lambda;=1,&rho;<sub>1</sub>=0.2*, and *-4<y<4*.<br>
The pressure is determined from the pressure balance *(P+B<sup>2</sup>/2=const)* and the plasma beta at the upstream region *(|y|>>&lambda;)* is 0.2.<br>
The reconnection is triggered by adding a magnetic perturbation around the center.

### Out-of-plane current

The resistivity profile influences the shape of the current sheet. Uniform resistivity tends to produce an elongated Sweet–Parker sheet. Here, both the kinematic viscosity and the resistivity decrease as exp(−r/λ), where r = √(x² + y²), as set in `dmhd2d_init_.cpp`.

At `t=90`, the colors show the out-of-plane current density `jz` calculated from the CT face fields. White lines trace the in-plane magnetic field. The right half of the domain shows the two branches of a Petschek-like current sheet.

![Out-of-plane current density and magnetic field lines at t = 90](../../imgs/MRX/Figure_1.png)

This figure comes from the [SERIAL run](../../SERIAL/MRX/README.md#out-of-plane-current). To reproduce its final time, set `N_OUT=18` and keep `DTREC=5` in `mymacros.hpp`. Run with eight MPI ranks for the default 8 × 1 decomposition, merge the results, and select index `18` in `batch.py`. The same plotting commands apply to the merged data.

### Code organization

The MPI `MHD2D` and `DMHD2D` implementations are in `../common/`. This directory retains `dmhd2d_init_.cpp` (including `setdc()`), parameters, macros, and the driver. The Makefile selects the dissipative sources with `DISSIPATION = 1`.

Run `make` in this directory; it compiles shared sources with the local `mymacros.hpp` and stores objects in `build/`. See [the MPI guide](../README.md) for build, execution, and result-merging instructions.

Random velocity perturbations use `rand_noise_mt()` with a common base seed and the X rank coordinate; ranks sharing an X subdomain use the same sequence across Y. The temporary `dvy` array is a checked `std::vector`. See [the MPI guide](../README.md) for fixed-seed runs and reproducibility limits.

The diffusion limit uses the global maximum dissipation coefficient and a safety factor of 6. Each Runge–Kutta stage advances the ideal, viscous, and resistive fluxes together.

## License

This project is licensed under the GNU General Public License v3.0 - see the [license](../../../license/COPYING) file for details.
