## Hall-MHD Orszag-Tang Vortex

This case evolves the Orszag-Tang vortex with the `HMHD2D` solver on a periodic unit square. Initially, the density is γ² and the pressure is γ, with γ = 5/3. The velocity is (−sin(2πy), sin(2πx), 0) and the magnetic field is (−sin(2πy), sin(4πx), 0).

### Temperature and out-of-plane magnetic field at t = 0.5

![Temperature (top) and out-of-plane magnetic field Bz (bottom) at t = 0.5 with HALLP=1, for ion inertial lengths 1/60 (left) and 1/12 (right).](../../imgs/h-OTvortex/temperature_bz_t0p5.png)

The columns compare `di=1e-2*(5.0/3.0)` (left, the supplied ion inertial length) and `di=5e-2*(5.0/3.0)` (right). The top row shows the temperature `pr/ro`, with all values above 1.2 shown in the same dark red. The bottom row shows the signed, cell-centered `bz`, which starts at zero and develops through the Hall term. Each row uses one color scale for both runs.

At the larger ion inertial length, the out-of-plane field extends over more of the domain. Its root-mean-square strength increases from 0.167 to 0.399, while the peak temperature decreases from 1.28 to 1.16. These values use the full data before color clipping.

Both runs used a 200 × 200 grid, LHLLD (`RMN=2`), second-order MUSCL with Minmod (`ODR=2`, `MUSCL_LIMITER=0`), `R_K=3`, `CTW=1`, and `CFL=0.4`. Gas pressure was held fixed during each Hall substep (`HALLP=1`). The artificial electron inertial length was one grid spacing (`D_ELE=1.0`, giving `de=0.005`), and Hall hyperdiffusion was disabled (`HDCOEF=0.0`).

To reproduce the figure, use the settings above with `DTREC=0.1` and `N_OUT=5` in `mymacros.hpp`. Set `di` in `hmhd2d_paras.cpp`, then rebuild and run once for each value. The driver shortens the final step to reach `t=0.5` exactly. Select output index `5` in `batch.py` to plot `pr/ro` and load `bz`.

### Serial configuration

Edit `mhd2d_init_.cpp` for the initial state and `hmhd2d_paras.cpp` for the domain and boundary conditions. The `setup_grid()` call uses coordinate shifts of `0.0, 0.0` for the initial sinusoidal profiles.

In `mymacros.hpp`, `D_ELE` sets the artificial electron inertial length in units of the smaller grid spacing, and `HDCOEF` controls magnetic hyperdiffusion during the Hall update. The electric fields inherit the periodic MHD boundaries in both directions. See the [Hall pressure update](../README.md#hall-pressure-update), [Hall hyperdiffusion settings](../README.md#hall-hyperdiffusion), and [electric-field correction](../README.md#artificial-electron-inertia).

A separate fourth-order test using a conservative Hall energy update without pressure recovery developed negative density near `t=0.311` with `di=1.0/6.0`, `D_ELE=1`, `HDCOEF=0`, and `CFL=0.4`.

Build, run, and inspect the output using the [2D serial guide](../README.md#how-to-run-the-simulation). The driver uses a variable timestep. Read the actual snapshot times from `dat/t.dat`.

## License

This project is licensed under the GNU General Public License v3.0 - see the [license](../../../license/COPYING) file for details.
