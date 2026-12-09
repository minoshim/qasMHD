## Hall-MHD Orszag-Tang Vortex

This case evolves the Orszag-Tang vortex with the `HMHD2D` solver on a periodic unit square. Initially, the density is γ² and the pressure is γ, with γ = 5/3. The velocity is (−sin(2πy), sin(2πx), 0) and the magnetic field is (−sin(2πy), sin(4πx), 0).

### Serial configuration

Edit `mhd2d_init_.cpp` for the initial state and `hmhd2d_paras.cpp` for the domain and boundary conditions. The `setup_grid()` call uses coordinate shifts of `0.0, 0.0` for the initial sinusoidal profiles.

In `mymacros.hpp`, `D_ION` sets the ion inertial length and `HDCOEF` controls magnetic hyperdiffusion during the Hall update. To compare runs with and without hyperdiffusion, keep `D_ION` fixed, set `HDCOEF` to zero for the reference run, and rebuild after each change. See the [Hall hyperdiffusion settings](../README.md#hall-hyperdiffusion).

The electric fields inherit the periodic MHD boundaries in both directions. This case defaults to `D_ELE=0`. To reproduce the 200×200 run with artificial electron inertia through t=0.6, set `D_ELE=1`, `ODR=2`, and `MUSCL_LIMITER=0` (Minmod) in `mymacros.hpp`, then rebuild. With the same `D_ION=1/6`, `HDCOEF=0`, and `CFL=0.4`, the fourth-order run with `D_ELE=1` develops negative density near t=0.311. See the [electric-field correction](../README.md#artificial-electron-inertia).

Build, run, and inspect the output using the [2D serial guide](../README.md#how-to-run-the-simulation). The driver uses a variable timestep. Read the actual snapshot times from `dat/t.dat`.

## License

This project is licensed under the GNU General Public License v3.0 - see the [license](../../../license/COPYING) file for details.
