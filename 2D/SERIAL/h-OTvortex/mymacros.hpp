#ifndef _MYMACROS_
#define _MYMACROS_

#define XMESH (200)		// Number of cells in X domain
#define YMESH (200)		// Number of cells in Y domain
#define N_OUT (6)		// Number of output
#define DTREC (0.1)	// Time step for output
#define CFL (0.4)		// CFL value

// Select solvers.
#define RMN (2)		 /* Riemann solver (0=Roe, 1=HLLD, 2=LHLLD, 3=MLAU) */
#define ODR (2)		 /* Spatial order (1,2,3,4). Never set >4 */
#define R_K (3)		 /* Temporal order (1,2,3). Never set >3 */

// MUSCL limiter for ODR=2. Other values fall back to Minmod.
#define MUSCL_LIMITER (4) /* 0=Minmod, 1=MC, 2=van Leer, 3=Koren, 4=Smooth Koren */

#define CTW (1)		 /* Flag for CT 2D upwind weighting (Minoshima+19, ApJS,242,14) */

// Inertia length for Hall MHD
#define D_ION (1e-1*(5.0/3.0))		// Ion inertia length
#define D_ELE (1.0)		// Artificial electron inertia length in units of min(dx,dy)

// Hyper diffusion for Hall MHD
#define HDCOEF (0.0)		// Hyper diffusion coefficient (def.=0, ~0.25 may be efficient)

// Fix gas pressure being constant during Hall steps, although violating total energy conservation
#define HALLP (1)		// 1 seems to be more robust

#endif
