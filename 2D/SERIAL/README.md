## qasMHD/2D/SERIAL

Serial codes for the following two-dimensional problems are available:

- `KHI`... Kelvin-Helmholtz instability[^1][^2];
- `MRX`... Magnetic reconnection[^3];
- [h-MRX](h-MRX/README.md) ... Hall magnetic reconnection with localized viscosity and resistivity;
- `OTvortex` ... Orszag-Tang vortex problem[^1][^3];
- [h-OTvortex](h-OTvortex/README.md) ... Orszag-Tang vortex with the Hall term;
- `RMI` ... Richtmyer-Meshkov instability[^1][^2];
- `RTI` ... Rayleigh-Taylor instability;
- `blast` ... blast wave propagation problem[^1][^3];
- `loop` ... field loop advection problem[^3].

### Project structure

- `common/` contains the shared `MHD2D`, Hall-MHD `HMHD2D`, dissipative `DMHD2D`, combined Hall and dissipative `HDMHD2D`, and gravity-aware `GMHD2D` classes and solvers, plus the build rules in `common/case.mk`.
- each problem directory retains its driver (`main.cpp`), initial conditions, parameters, macros, and a small `Makefile`;
- `python/` contains visualization scripts linked from each problem directory.

The sources in this directory's `common/` are compiled separately for each problem, using that problem's `mymacros.hpp`. They are not a precompiled class library. The repository-level `common/` supplies the numerical kernels in `libqasmhd.a`.

`common/mhd2d_control.cpp` shares timestep initialization and validation across the 2D serial classes. It aligns the initial timestep to the output interval and checks invalid time parameters, integer step-count overflow, and floating-point failure to advance time. `common/mhd2d_io.hpp` provides output checks and serial error termination. Unlike MPI, SERIAL does not load or save restart checkpoints.

| Problem | Class | Initial-condition source |
| --- | --- | --- |
| KHI, OTvortex, blast, loop | `MHD2D` | `mhd2d_init_.cpp` |
| h-OTvortex | `HMHD2D` | `mhd2d_init_.cpp` |
| MRX | `DMHD2D` | `dmhd2d_init_.cpp` (also defines `setdc()`) |
| h-MRX | `HDMHD2D` | `dmhd2d_init_.cpp` (also defines `setdc()`) |
| RMI | Local derived class `RMI2D` | `rmi2d_init_.cpp` |
| RTI | `GMHD2D` | `gmhd2d_init_.cpp` (also defines the hydrostatic energy correction in `bound()`) |

The hydrostatic energy boundary correction used by RTI assumes density, velocity, and magnetic field are extended unchanged from the interior.

RMI keeps `rmi2d_class.hpp/.cpp` locally for its inflow boundary. MRX and RTI select their additional shared sources with `DISSIPATION := 1` and `GRAVITY := 1`, respectively, in their Makefiles.

### Configuring a problem

- Edit the initial-condition source listed above for the physical setup.
- Edit the case's `*_paras.cpp` for the domain and boundary conditions. `setup_grid(xmin, xmax, ymin, ymax)` takes physical domain bounds excluding ghost cells and sets the coordinates, mesh spacings, and initial timestep. Optional `xshift, yshift` arguments specify offsets in cell widths: both default to `0.5`; OTvortex explicitly uses `0.0, 0.0` to preserve its original coordinates.
- The output directory defaults to `./dat/`. To change it, assign `fildir` in `paras()` and create the directory before running.
- Edit `mymacros.hpp` for mesh size, output intervals, CFL, and solver choices. `RMN` (0–3), `ODR` (1–4), and `R_K` (1–3) are checked by `static_assert` in the shared class header. `CTW` controls multidimensional CT upwinding[^3].
- For second-order MUSCL reconstruction (`ODR=2`), set `MUSCL_LIMITER` in `mymacros.hpp` (e.g., `4` for Smooth Koren, default `0` for Minmod). See the [limiter settings and comparison plot](../../README.md#muscl-limiter-selection).

KHI, MRX, h-MRX, RMI, and RTI use `rand_noise_mt()` with `std::mt19937` when random perturbations are enabled by `RANDOM`. Their seed is currently time-based. For reproducible runs, replace the seed assignment in the case's initial-condition source with a fixed value such as `unsigned seed=10;`, then rebuild. RMI retains its generator between inflow updates; other cases use it only during initialization. Sequences differ from the legacy `rand_noise()` generator even for the same seed.

### Hall pressure update

For a Hall-MHD case, set `HALL := 1` in the case Makefile. Set the ion inertial length `di` in the case's `hmhd2d_paras.cpp` (h-OTvortex) or `hdmhd2d_paras.cpp` (h-MRX) and rebuild. The default `di=0.0` skips Hall subcycling. A nonzero value enables Hall substeps before each ideal MHD step.

Set `HALLP` in the case's `mymacros.hpp` and rebuild. Density and momentum stay fixed during each Hall substep. The solver saves the gas pressure at the start of the substep and uses the updated cell-centered magnetic field after the final Runge–Kutta stage.

- `HALLP=0` (default when omitted) advances total energy using its Hall flux. If the resulting gas pressure is zero or negative in a cell, the solver recomputes that cell's total energy using its saved pressure. This correction can change the energy integral.
- `HALLP=1` (any nonzero value) holds gas pressure fixed in every cell by recomputing total energy from the saved pressure and updated magnetic field. This can suppress grid-scale temperature oscillations, at the cost of total-energy conservation. The ideal MHD step still evolves total energy in both modes.

### Hall hyperdiffusion

To damp grid-scale magnetic fluctuations, set `#define HDCOEF (0.25)` in the case's `mymacros.hpp` and rerun `make`. Omitting the macro or setting it to zero disables hyperdiffusion. The solver clamps the coefficient to `[0, 1]` and uses it in both directions.

The Hall update adds fourth-derivative numerical diffusion to the tangential magnetic components (`By, Bz` at x-faces and `Bz, Bx` at y-faces). With `HALLP=0`, it also corrects the Hall total-energy flux. The in-plane magnetic field is advanced by constrained transport. When comparing coefficients, check the minimum thermal pressure as well as the magnetic fluctuations. Negative pressure can develop even with hyperdiffusion enabled.

### Artificial electron inertia

Set `D_ELE` in the case's `mymacros.hpp` and assign `de=dr*D_ELE` after `setup_grid()` in the case's `paras()`. Here `dr=min(dx,dy)`. A value of `0` disables the correction and `1` sets the artificial length to one cell width on the finer axis.

As in 1D, the filter solves `(1 − de² ∇²) Enew = Eorg` with unit reference density at every ideal and Hall RK stage. It corrects the two face fields and the CT corner field. Their increments also correct the total-energy flux during ideal MHD updates and during Hall updates with `HALLP=0`. The Hall timestep and the numerical flux use the same whistler speed cap.

For `D_ELE > 0`, the solver infers each electric boundary from the density, momentum, and magnetic flags in that direction. A periodic direction needs no extra settings. At a reflecting boundary, the terms in `−v × B` and, when `di != 0`, `(curl B) × B / ρ` must give the same parity for that component. For example, an x boundary with even density, momentum parities `(−,+,+)`, and magnetic parities `(+,−,−)` gives `(Ex,Ey,Ez) = (−,+,+)`.

If the terms disagree or a required MHD flag has no reflection parity (e.g. open), the diagnostic names the entry to set in the case's `paras()`. Set only the components that need a prescribed condition, e.g. `ednys[2]=-1;` for zero `Ez` on the y boundaries. Both arrays use the order `Ex, Ey, Ez`. An explicit periodic (`0`), homogeneous Neumann (`+1`), or homogeneous Dirichlet (`-1`) flag takes precedence over inference.

### How to run the simulation

After building `libqasmhd.a` as described in the [root README](../../README.md#installation), run the following commands from `2D/SERIAL/`:

```sh
cd OTvortex/
make
mkdir -p dat
OMP_NUM_THREADS=2 ./a.out
```

Use the C++ compiler and flags configured in the repository's `Makefile.inc`. This is a single-process program with OpenMP support; no MPI launcher is needed. `OMP_NUM_THREADS=1` runs with one thread.

The executable is `a.out`; object and dependency files are stored in each problem's `build/`. Results are written to `dat/`. Local macro and shared-header edits are tracked by dependency files: rerun `make` after editing. Rebuild the repository-level library after changing its sources; after changing compiler flags, clean and rebuild both the library objects and the case objects.

`make clean` removes `a.out` and the current build's object/dependency files, but preserves results. `make cdata` deletes `dat/*.dat`; use it deliberately. A new simulation can overwrite existing output files, so preserve previous results first.

### How to check the result

From the problem directory, start Python 3 with NumPy and Matplotlib installed:

```sh
python
```

Then execute the linked script in the interactive session:

```pycon
>>> exec(open("batch.py").read())
```

Enter `dat` when prompted for the data directory, then select an output index. The `batch.py` and `python/` links let these commands run directly from each problem directory. Keeping the Python session open allows further inspection of the loaded data and figures.

To load all output times, execute `exec(open("python/batch_a.py").read())` instead.

The `outdat_XXXXX.dat` files contain eight float64 fields in the order `rho, mx, my, mz, Bx, By, Bz, E`, including ghost cells. `Bx` and `By` are CT face values; `Bz` is cell-centered. Both scripts remove the ghost cells and average adjacent faces to obtain cell-center `bx, by`.

In both scripts, `bx, by, bz` are cell-center fields, while `bxct, byct` retain the CT face fields, including the right/top boundary faces. `divb` is the second-order CT divergence at cell centers. As in the MPI scripts, `jz` is the CT curl at interior corners, with shape `(len(y)-1,len(x)-1)` and coordinates `xjz, yjz`; `batch_a.py` adds a leading time dimension. Plot it with `plt2d.image(xjz, yjz, jz)`, or `jz[sst]` after loading all times. The original conserved arrays in `data` are preserved.

Both `batch.py` and `batch_a.py` automatically subtract `rho*phi_g` when `g_potential.dat` is present in the selected data directory; without it, they use the ordinary MHD pressure formula. Keep each output set with its matching potential file, and do not leave a stale potential file in a non-gravitating run's directory. See [RTI/README.md](RTI/README.md) for the file format.

## License

This project is licensed under the GNU General Public License v3.0 - see the [license](../../license/COPYING) file for details.

[^1]: [Minoshima T., Kitamura K., and Miyoshi T. 2020, ApJS](https://iopscience.iop.org/article/10.3847/1538-4365/ab8aee/meta)
[^2]: [Minoshima T. and Miyoshi T. 2021, JCP](https://www.sciencedirect.com/science/article/pii/S0021999121005349)
[^3]: [Minoshima T., Miyoshi T., and Matsumoto Y. 2019, ApJS](https://iopscience.iop.org/article/10.3847/1538-4365/ab1a36/meta)
