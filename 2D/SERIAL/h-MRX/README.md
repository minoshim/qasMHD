## Hall magnetic reconnection

This case adds Hall drift to the [MRX Harris current sheet](../MRX/README.md) using `HDMHD2D`. A localized magnetic perturbation triggers reconnection. The initial guide field is zero, so the out-of-plane field `bz` is a useful diagnostic of the Hall update.

### Configuration

The default grid is 1024 × 128.

- Edit `hdmhd2d_paras.cpp` for the domain, boundaries, and ion inertial length `di`. The default `di=0.5` is half the initial sheet half-width. The domain is periodic in x. At the reflecting y walls, the electric-field filter uses odd tangential components (`Ex`, `Ez`) and an even normal component (`Ey`).
- Edit `dmhd2d_init_.cpp` for the initial conditions and the spatial profiles in `DMHD2D::setdc()`. Viscosity and resistivity are uniform by default. Set the Reynolds numbers `REV` and `REM` in `mymacros.hpp` (both default to 200).
- In `mymacros.hpp`, `D_ELE=1.0` sets the artificial electron inertial length to one grid spacing, `HDCOEF=0.0` disables Hall hyperdiffusion, and `HALLP=1` holds gas pressure fixed during each Hall substep.

The Makefile selects both `HALL := 1` and `DISSIPATION := 1`. Each step advances the Hall substeps first, then combines the ideal, viscous, and resistive fluxes in the same Runge–Kutta stages. With artificial electron inertia enabled, the electric-field correction includes the resistive field.

To compare with MRX without Hall drift or electric-field filtering, set `di=0.0` and `D_ELE=0.0`. Match the dissipation profiles and Reynolds numbers in both cases.

See the [2D serial guide](../README.md) for build, run, and visualization commands.

## License

This project is licensed under the [GNU General Public License v3.0](../../../license/COPYING).
