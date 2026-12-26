## qasMHD/1D/SERIAL

Serial codes for the following one-dimensional problems are available:

- `shock`... standard shock tube problems[^1];
- `wave`... MHD wave propagation problems[^2];
- `h-shock` ... Hall-MHD shock tube problems;
- `h-wave` ... Hall-MHD wave propagation problems.

### Project structure

- `common/` contains the shared `MHD1D` and Hall-MHD `HMHD1D` classes and solvers, plus the build rules in `common/case.mk`;
- each problem directory retains its driver (`main.cpp`), initial conditions, parameters, macros, and a small `Makefile`;
- `python/` contains visualization and spectrum-analysis scripts linked from each problem directory.

The sources in this directory's `common/` are compiled separately for each problem, using that problem's `mymacros.hpp`. They are not a precompiled class library. The repository-level `common/` supplies the numerical kernels in `libqasmhd.a`.

| Problem | Class | Initial-condition source |
| --- | --- | --- |
| shock, wave | `MHD1D` | `mhd1d_init_.cpp` |
| h-shock, h-wave | `HMHD1D` | `mhd1d_init_.cpp` |

The Hall-MHD problems select their additional shared sources with `HALL := 1` in their Makefiles.

### Configuring a problem

- Edit the initial-condition source listed above for the physical setup.
- Edit `mhd1d_paras.cpp` (`hmhd1d_paras.cpp` for Hall-MHD) for the domain and boundary conditions. `setup_grid(xmin, xmax)` takes physical domain bounds excluding ghost cells and sets the cell-centered coordinates, mesh spacing, and initial timestep.
- For Hall-MHD, set the ion inertial length `di` in `HMHD1D::paras()` and rebuild. A positive `di` selects RK3 for the combined MHD and Hall update. With `di=0.0`, the solver uses `R_K` and omits the Hall flux.
- The output directory defaults to `./dat/`. To change it, assign `fildir` in `paras()` and create the directory before running.
- Edit `mymacros.hpp` for mesh size, output intervals, CFL, and solver choices. `RMN` (0–3), `ODR` (1–4), and `R_K` (1–3) are checked by `static_assert` in the shared class header.
- For second-order MUSCL reconstruction (`ODR=2`), set `MUSCL_LIMITER` in `mymacros.hpp` (e.g., `4` for Smooth Koren, default `0` for Minmod). See the [limiter settings and comparison plot](../../README.md#muscl-limiter-selection).

The wave and h-wave problems use `rand_noise_mt()` with a local `std::mt19937` during initialization. Their seed is fixed at `10` in `mhd1d_init_.cpp`; edit that assignment and rebuild to change it. Sequences differ from the legacy `rand_noise()` generator even for the same seed.

### Hall hyperdiffusion

In `h-wave` and `h-shock`, `hall_flux()` adds the centered Hall and hyperdiffusive magnetic fluxes to the MHD fluxes at each RK stage. Artificial electron inertia, when enabled, corrects the combined electric field once per stage. The solver advances total energy in conservative form and recovers pressure from the conserved variables. With `D_ELE=0`, the spatial discretization converts magnetic energy lost to hyperdiffusion into internal energy. The earlier split solvers `halls()` and `hall_()` remain available in the source. Only `hall_()` uses `HALLP`.

Both cases set `D_ELE` to `0.0` (off) and `HDCOEF` to `(2.0/3.0)` in `mymacros.hpp`. `D_ELE` sets the artificial electron inertial length in grid spacings. `HDCOEF` controls fourth-derivative diffusion of `By` and `Bz` and is clamped to `[0, 1]`. Larger values damp short-wavelength whistler waves more strongly. Set either macro to `0.0` or omit it to disable that effect, then rerun `make`.

### How to run the simulation

After building `libqasmhd.a` as described in the [root README](../../README.md#installation), run the following commands from `1D/SERIAL/`:

```sh
cd shock/
make
mkdir -p dat
OMP_NUM_THREADS=2 ./a.out
```

Use the C++ compiler and flags configured in the repository's `Makefile.inc`. This is a single-process program with OpenMP support; no MPI launcher is needed. `OMP_NUM_THREADS=1` runs with one thread.

The executable is `a.out`; object and dependency files are stored in each problem's `build/`. Results are written to `dat/`. Local macro and shared-header edits are tracked by dependency files: rerun `make` after editing. Rebuild the repository-level library after changing its sources; after changing compiler flags, clean and rebuild both the library objects and the case objects.

`make clean` removes `a.out` and the current build's object/dependency files, but preserves results. `make cdata` deletes `dat/*.dat`; use it deliberately. A new simulation can overwrite existing output files, so preserve previous results first.

### Time stepping

The supplied drivers use `setdt(1)` followed by `exec_(0)`. The initial CFL timestep is aligned to the output interval with `nrec=max(1,ceil(DTREC/dt))` and `dt=DTREC/nrec`, then kept fixed for `nrec*N_OUT` steps. Hall-MHD adds the whistler speed to the flow and fast-mode speeds in each cell before taking the grid maximum. All variables use this common timestep.

With `exec_(1)`, the solver recalculates the CFL timestep every two full steps and shortens the final step as needed to reach `N_OUT*DTREC` exactly. Intermediate outputs are written at the end of the first step that reaches or passes each scheduled time. Use `t.dat` for the actual output times. SERIAL runs do not load or save restart checkpoints.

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

The `outdat_XXXXX.dat` files contain eight float64 fields in the order `rho, mx, my, mz, Bx, By, Bz, E`, including ghost cells. Both scripts remove the ghost cells and derive velocity and pressure from the conserved fields.

For wave spectra, see the scripts and examples in the wave and h-wave problem directories.

## License

This project is licensed under the GNU General Public License v3.0 - see the [license](../../license/COPYING) file for details.

[^1]: [Miyoshi T. and Kusano K. 2005, JCP](https://www.sciencedirect.com/science/article/pii/S0021999105001142?via%3Dihub)
[^2]: [Minoshima T., Kitamura K., and Miyoshi T. 2020, ApJS](https://iopscience.iop.org/article/10.3847/1538-4365/ab8aee/meta)
