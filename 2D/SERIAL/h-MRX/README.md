## Hall magnetic reconnection

This case adds Hall drift to the [MRX Harris current sheet](../MRX/README.md) using `HDMHD2D`. A localized magnetic perturbation triggers reconnection. The initial guide field is zero, so the out-of-plane field `bz` is a useful diagnostic of the Hall update.

### Comparison with resistive MHD

The figures and measurements below come from the MPI runs. The SERIAL cases use the same physical and numerical settings. Both models start from the same perturbed current sheet and use the same localized viscosity and resistivity. The Hall run uses `di=0.5`, an artificial electron inertial length of one cell (`de=0.0625`), and fixed gas pressure during Hall substeps (`HALLP=1`).

![Reconnection rate versus time and transverse jet profiles. The Hall run peaks earlier and has a broader jet at x = 4.](../../imgs/h-MRX/rate_jet.png)

**Reconnection rate.** The peak normalized rate in Hall MHD is **2.57 times the resistive MHD peak**. It reaches 0.0310 over t ≈ 50–55, compared with 0.0121 over t ≈ 70–75 in resistive MHD. The Hall rate falls below the MHD rate after t ≈ 80. Each point shows the average over the preceding output interval, plotted at its end.

**Downstream jet.** The Hall exhaust opens wider near the X-point. At t ≈ 75 and x = 4, the full width at half maximum (FWHM) of the outflow velocity is **0.82 in Hall MHD and 0.39 in resistive MHD**. The dashed segments mark half of each profile's own maximum. The Hall jet has a lower peak speed at this cut despite the faster reconnection.

![Velocity along x (top) and out-of-plane magnetic field (bottom) near the X-point at t ≈ 75. The Hall run shows four lobes of alternating magnetic polarity.](../../imgs/h-MRX/outflow_bz_t75.png)

**Quadrupolar magnetic field.** The top row shows the two oppositely directed jets. The dashed lines mark the cut at x = 4. The bottom row shows the out-of-plane field with thin curves tracing the in-plane field lines. In resistive MHD, `bz` stays zero. In Hall MHD, `bz` is positive above the left jet and below the right jet, and negative in the other two lobes. Each row uses a common color scale.

### Reproducing the comparison

In both `MRX` and `h-MRX`, set `N_OUT=22` and keep `DTREC=5` in `mymacros.hpp` to stop at t = 110. Use 1024 × 128 cells, LHLLD, second-order MUSCL with Minmod, three-stage Runge–Kutta, `CTW=1`, `CFL=0.4`, and `RANDOM=0`. Build each case and use a separate, empty output directory.

- **[SERIAL](../../SERIAL/README.md#how-to-run-the-simulation)** — Run `./a.out` and read the output directly.
- **[MPI](../../MPI/README.md#how-to-run-the-simulation)** — Use eight MPI ranks (8 × 1) with one OpenMP thread each, then run `./merge.out dat`.

Run the following from each case directory in a fresh Python session with NumPy, Matplotlib, and SciPy installed. Enter `dat` when prompted.

```python
exec(open("python/batch_a.py").read())
nt, ny, nx = bx.shape  # Use physical cells only, excluding SERIAL ghost cells.
exec(open("../../MPI/python/cal_mrx_rate.py").read())
k = mrate.argmax()
print("Peak interval and rate", t[k-1:k+1], mrate[k])

i = np.searchsorted(x, 4.0)
jet = vx[15, :, i-1:i+1].mean(axis=1)
half = jet.max() / 2
j = np.flatnonzero(np.diff(jet >= half))
edges = y[j] + dy * (half - jet[j]) / (jet[j+1] - jet[j])
print("Time and jet FWHM", t[15], edges[1] - edges[0])
```

The shared [`cal_mrx_rate.py`](../../MPI/python/cal_mrx_rate.py) integrates |Bₓ| along y and takes the minimum over x. It divides the decrease in this flux by twice the elapsed time and by the initial upstream Alfvén speed. Plot `mrate[1:]` against `t[1:]`. The maps and jet profile use output 15. The profile averages the two columns bracketing x = 4. Linearly interpolate the two half-maximum crossings in y to measure its width.

### Configuration

- Edit `hmhd2d_paras.cpp` for the domain, boundaries, and ion inertial length `di`. The default `di=0.5` is half the initial sheet half-width. The domain is periodic in x. At the reflecting y walls, the electric-field filter uses odd tangential components (`Ex`, `Ez`) and an even normal component (`Ey`).
- Edit `dmhd2d_init_.cpp` for the initial conditions and the spatial profiles in `DMHD2D::setdc()`. Both runs use ν = η = 0.005 exp(−r/λ), where r is the distance from the origin and λ = 1 is the initial sheet half-width. Set the Reynolds numbers `REV` and `REM` in `mymacros.hpp` (both default to 200).
- In `mymacros.hpp`, `D_ELE=1.0` sets the artificial electron inertial length to one grid spacing and `HDCOEF=0.0` disables Hall hyperdiffusion. With `HALLP=1`, the Hall update holds gas pressure fixed and does not conserve total energy. At t = 110, the domain-integrated total energy in this Hall run was 2.54% below its initial value.

The Makefile selects both `HALL := 1` and `DISSIPATION := 1`. Each step advances the Hall substeps first, then combines the ideal, viscous, and resistive fluxes in the same Runge–Kutta stages. With artificial electron inertia enabled, the electric-field correction includes the resistive field.

To recover the MRX calculation with this driver, set `di=0.0` and `D_ELE=0.0` and keep the same dissipation profiles and Reynolds numbers.

## License

This project is licensed under the [GNU General Public License v3.0](../../../license/COPYING).
