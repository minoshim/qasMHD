#ifndef _MYMACROS_
#define _MYMACROS_

#define XMESH (256)	   // Number of cells in computational domain
#define N_OUT (4095)	   // Number of output
#define DTREC (0.005)	   // Time step for output
#define CFL (0.4)	   // CFL value

// Select solvers.
#define RMN (2)		 /* Riemann solver (0=Roe, 1=HLLD, 2=LHLLD, 3=MLAU) */
#define ODR (4)		 /* Spatial order (1,2,3,4) */
#define R_K (3)		 /* Temporal order (1,2,3) */

// MUSCL limiter for ODR=2. Other values fall back to Minmod.
#define MUSCL_LIMITER (0) /* 0=Minmod, 1=MC, 2=van Leer, 3=Koren, 4=Smooth Koren */

// Inertia length for Hall MHD
#define D_ION (1e-2)		// Ion inertia length
#define D_ELE (0.0)		// "Artificial" electron inertia length relative to grid width

// Hyper diffusion for Hall MHD
#define HDCOEF (0.0)		// Hyper diffusion coefficient (def.=0, ~0.25 may be efficient)

// Restore the pre-Hall gas pressure: 0 only where updated P <= 0, nonzero in every cell.
#define HALLP (0)		// Default = 0

#endif
