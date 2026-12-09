## Hall-MHD Orszag-Tang Vortex

This case evolves the Orszag-Tang vortex with the `HMHD2D` solver on a periodic unit square. Initially, the density is γ² and the pressure is γ, with γ = 5/3. The velocity is (−sin(2πy), sin(2πx), 0) and the magnetic field is (−sin(2πy), sin(4πx), 0).

### Temperature and out-of-plane magnetic field at t = 0.5

![Temperature (top) and out-of-plane magnetic field Bz (bottom) at t = 0.5 for ion inertial lengths 1/60 (left) and 1/12 (right).](../../imgs/h-OTvortex/temperature_bz_t0p5.png)

The columns compare `D_ION=1e-2*(5./3.)` (left) and `D_ION=5e-2*(5./3.)` (right). The top row shows the temperature `pr/ro`, with all values above 1.2 shown in the same dark red. The bottom row shows the signed, cell-centered `bz`, which starts at zero and develops through the Hall term. Each row uses one color scale for both runs.

At the larger ion inertial length, the hot band near the center is more pronounced. The peak temperature increases from 1.49 to 1.95, and the root-mean-square `bz` over the domain increases from 0.166 to 0.399.

Both runs used a 200 × 200 grid, LHLLD (`RMN=2`), second-order MUSCL with Minmod (`ODR=2`, `MUSCL_LIMITER=0`), `R_K=3`, `CTW=1`, and `CFL=0.4`. The artificial electron inertial length was one grid spacing (`D_ELE=1.0`, giving `de=0.005`), and Hall hyperdiffusion was disabled (`HDCOEF=0.0`).

The example runs use `DTREC=0.1` and `N_OUT=6`. For this figure the step crossing `t=0.5` was shortened to land exactly on that time. To reproduce the same snapshot with the standard driver, set `N_OUT=5` so that `t=0.5` is the final time, rebuild for each `D_ION`, and select output index `5` in `batch.py`. It plots `pr/ro` by default and also loads `bz`.

### Serial configuration

Edit `mhd2d_init_.cpp` for the initial state and `hmhd2d_paras.cpp` for the domain and boundary conditions. The `setup_grid()` call uses coordinate shifts of `0.0, 0.0` for the initial sinusoidal profiles.

In `mymacros.hpp`, `D_ION` sets the ion inertial length, `D_ELE` sets the artificial electron inertial length in units of the smaller grid spacing, and `HDCOEF` controls magnetic hyperdiffusion during the Hall update. The electric fields inherit the periodic MHD boundaries in both directions. See the [Hall hyperdiffusion settings](../README.md#hall-hyperdiffusion) and [electric-field correction](../README.md#artificial-electron-inertia).

A separate fourth-order test with `D_ION=1/6`, `D_ELE=1`, `HDCOEF=0`, and `CFL=0.4` developed negative density near `t=0.311`.

Build, run, and inspect the output using the [2D serial guide](../README.md#how-to-run-the-simulation). The driver uses a variable timestep. Read the actual snapshot times from `dat/t.dat`.

## License

This project is licensed under the GNU General Public License v3.0 - see the [license](../../../license/COPYING) file for details.
