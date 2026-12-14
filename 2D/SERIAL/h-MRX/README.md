## Hall magnetic reconnection

This case adds Hall drift to the [MRX Harris current sheet](../MRX/README.md). A localized magnetic perturbation triggers reconnection. Viscosity and resistivity peak at the center of the sheet and decrease exponentially with distance. The initial guide field is zero, so the out-of-plane field `bz` is a useful diagnostic of the Hall update.

### Configuration

- Edit `hdmhd2d_paras.cpp` for the domain, boundaries, and ion inertial length `di`. The default `di=1.0` equals the initial sheet half-width. The domain is periodic in x. At the reflecting y walls, the optional electric-field filter uses odd tangential components (`Ex`, `Ez`) and an even normal component (`Ey`).
- Edit this directory's `dmhd2d_init_.cpp` for the initial conditions and the spatial profiles in `DMHD2D::setdc()`. Set the Reynolds numbers `REV` and `REM` in `mymacros.hpp`.
- `D_ELE`, `HDCOEF`, and `HALLP` in `mymacros.hpp` control artificial electron inertia, Hall hyperdiffusion, and the Hall pressure update. All three default to zero here. To reproduce the dissipative MRX case, set `di=0.0`, keep `D_ELE=0.0`, and use matching MRX settings.

The Makefile selects both `HALL := 1` and `DISSIPATION := 1`. Each outer step advances Hall substeps followed by diffusion-limited substeps that combine the ideal, viscous and resistive fluxes. With artificial electron inertia enabled, the electric-field correction includes the resistive field. See the [2D serial guide](../README.md) for build, run, and visualization commands.

## License

This project is licensed under the [GNU General Public License v3.0](../../../license/COPYING).
