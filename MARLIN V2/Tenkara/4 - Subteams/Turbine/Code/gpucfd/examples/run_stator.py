"""Steady SST solve of a stator/vane passage meshed by your build_cascade_mesh().

    python examples/run_stator.py --mesh output/cascade.msh --device cuda
    (or pass --build to call your meshing script first; edit the import below)

NOTE: written against the mesh groups your script emits: inlet, outlet, blade,
periodic_bottom, periodic_top.  Not yet run on a gmsh-generated mesh.
"""
import argparse, math, sys, os
import torch
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from gpucfd import Gas, Mesh, SpatialOperator, bc, integrators, io, turbulence as tb

ap = argparse.ArgumentParser()
ap.add_argument("--mesh", default="output/cascade.msh")
ap.add_argument("--device", default="cuda")
ap.add_argument("--fp32", action="store_true", help="float32 state (geometry is precomputed in fp64)")
ap.add_argument("--iters", type=int, default=6000)
ap.add_argument("--out", default="output/solution.vtk")
a = ap.parse_args()

# ----------------------------- case definition (SI units) -----------------------------
P0, T0 = 2.0e6, 1050.0          # inlet total conditions
ALPHA_DEG = 0.0                  # inlet flow angle from +x
P_OUT = 1.6e5                    # exit static pressure
TU, MU_RATIO = 0.05, 100.0       # inlet turbulence intensity / mu_t/mu
gas = Gas(gamma=1.33, R=287.0)   # hot-gas values; viscosity law is Sutherland (edit Gas for your gas)

torch.set_default_dtype(torch.float32 if a.fp32 else torch.float64)
mesh = Mesh.from_msh(a.mesh, periodic=(("periodic_bottom", "periodic_top"),))

# inlet k/omega from Tu and a rough inlet velocity estimate (Mach ~0.2)
Tin = T0 / (1 + 0.5 * (gas.gamma - 1) * 0.04); rho_in = P0 / (gas.R * T0)
U_est = 0.2 * math.sqrt(gas.gamma * gas.R * Tin)
k_in, w_in = tb.sst_freestream(U_est, rho_in, gas.mu(torch.tensor(Tin)).item(), TU, MU_RATIO)

outlet = bc.PressureOutlet(P_OUT)
bcs = {"inlet": bc.SubsonicInlet(P0, T0, ALPHA_DEG, k_in, w_in),
       "outlet": outlet,
       "blade": bc.Wall("noslip"),            # adiabatic; Wall(T_wall=...) for isothermal
       "periodic_bottom": None, "periodic_top": None}
bcs = {k: v for k, v in bcs.items() if v is not None}

op = SpatialOperator(mesh, gas, bcs, model="sst", device=a.device,
                     dtype=torch.float32 if a.fp32 else torch.float64, flux="hllc")

# start at modest Mach from the inlet total state, then ramp the back-pressure
M0 = 0.3
p0s, T0s = gas.static_from_total(P0, T0, M0)
rho0 = p0s / (gas.R * T0s); u0 = M0 * math.sqrt(gas.gamma * gas.R * T0s)
U = op.initial_state(rho0, u0 * math.cos(math.radians(ALPHA_DEG)), u0 * math.sin(math.radians(ALPHA_DEG)),
                     p0s, k_in, w_in)
for frac in (0.0, 0.25, 0.5, 0.75, 1.0):                    # back-pressure continuation
    outlet.p = p0s + frac * (P_OUT - p0s)
    U, _ = integrators.steady(op, U, n_iter=a.iters // 5, cfl_start=1.0, cfl_max=20.0,
                              cfl_ramp_iters=500, sweeps=8, tol_drop=6, print_every=200)

mdot_in = -op.aux["Fbuf"][op.groups[0]["fs"]][:, 0].sum().item()
mdot_out = op.aux["Fbuf"][op.groups[1]["fs"]][:, 0].sum().item()
print(f"mass flow per unit depth: in {mdot_in:.4f}  out {mdot_out:.4f} kg/s/m")
os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
io.write_vtk(a.out, mesh, io.fields(op, U))
