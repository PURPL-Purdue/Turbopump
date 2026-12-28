# gpucfd — 2D compressible RANS (k-ω SST) on the GPU with PyTorch

Reads the `.msh` (Gmsh 2.2 ASCII) written by `build_cascade_mesh()` and solves compressible
Navier–Stokes + Menter SST (2003) on mixed tri/quad meshes, steady or transient, density-based.

    gpucfd/gas.py          ideal gas, Sutherland, conversions        (state: rho, rho u, rho v, rho E, rho k, rho omega)
    gpucfd/mesh.py         msh reader, FV topology, periodic merge, padded cell->face tables
    gpucfd/fluxes.py       HLLC / Rusanov, physical + conservative flux kernels
    gpucfd/turbulence.py   SST blending, eddy viscosity, sources
    gpucfd/bc.py           Wall, SubsonicInlet, SupersonicInlet, PressureOutlet, Extrapolate, ExternalState
    gpucfd/spatial.py      SpatialOperator.rhs(U,t) = dU/dt   <-- the one shared operator
    gpucfd/integrators.py  steady (local pseudo-time), dual_time (BDF1/2), ssp_rk3
    gpucfd/io.py           derived fields, VTK, wall data

Steady, dual-time and RK3 all call `SpatialOperator.rhs`; the implicit solver differs only in
how it builds the (matrix-free) linear system. Periodic boundaries are merged into ordinary
faces in `mesh.py`, so the operator has no periodic special cases.

## Validation status (CPU only; no GPU or gmsh was available while developing)
* Uniform flow preserved to ~1e-11 relative across periodic faces and mixed cells.
* Laminar flat plate: Cf within ~0.5% of Blasius at x/L=0.2–0.4 (needs ~4000 its; see limitations).
* SST flat plate (TMR freestream k=1e-6 a², ω=5U/L): turbulent BL, y+≈0.6, Cf within ~10% of correlation.
* Dual-time BDF2 vs explicit RK3 (Euler pulse): agree to ~1% of the pulse change at 20x the explicit dt.
Run: `python tests/test_plate.py laminar 4200 0.01 2e-6 40`, `... sst 2200 1.0 5e-6 40`, `python tests/test_transient.py`.

## Sliding rotor/stator (not implemented yet — hooks only)
Give each blade row its own `Mesh` + `SpatialOperator`. Make the interface groups `bc.ExternalState`;
before each `rhs` call, a coupler interpolates donor-domain primitive states along the interface
(shifted in y by U_rotor * t, with the relative-velocity transform for a rotor-frame domain) and writes them
to `ExternalState.W_ghost`. Unsteady runs: `dual_time` per domain with a shared physical dt.

## Known limitations / next steps
* Inner implicit solve is point-Jacobi: robust but slow in the wall-normal direction (laminar plate needed
  ~4000 its). Highest-value upgrade: wall-normal line-implicit (block tridiagonal) or matrix-free GMRES.
* k, ω are convected first-order (standard, robust); mean flow is 2nd order with Venkatakrishnan limiter.
* No transition model, no wall functions, no non-reflecting BCs, no real-gas properties.
* Not yet profiled on GPU; next steps are CUDA graphs / torch.compile for `rhs`, fused Triton kernels for
  the face flux + gather, and float32 state (supported: `--fp32`, geometry stays fp64).
