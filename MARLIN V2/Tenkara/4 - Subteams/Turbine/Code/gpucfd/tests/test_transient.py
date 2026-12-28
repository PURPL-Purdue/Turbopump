"""Transient smoke test: dual-time BDF2 vs explicit RK3 on the same perturbed uniform flow (Euler)."""
import sys, torch
sys.path.insert(0, "/home/claude/gpucfd"); sys.path.insert(0, "/home/claude/gpucfd/tests")
from gpucfd import Gas, Mesh, SpatialOperator, bc, integrators
from make_plate_mesh import make_plate_mesh
torch.set_default_dtype(torch.float64)
L = 0.01
make_plate_mesh("/tmp/pt.msh", L=L, H=L, x_up=0.2*L, x_down=0.5*L, nx_up=12, nx_plate=30, nx_down=12, ny=12, first=2e-5)
mesh = Mesh.from_msh("/tmp/pt.msh", verbose=False); gas = Gas()
p, T, M = 1e5, 300., 0.3; rho = p/(gas.R*T); a = (gas.gamma*gas.R*T)**.5; U0 = M*a; f = 1+.2*M*M
bcs = {"inlet": bc.SubsonicInlet(p*f**3.5, T*f, 0.0, 1e-6, 1.0), "outlet": bc.PressureOutlet(p), "wall": bc.Wall("slip")}
op = SpatialOperator(mesh, gas, bcs, model="euler", device="cpu")
Ui = op.initial_state(rho, U0, 0.0, p, 1e-6, 1.0)
xc = torch.as_tensor(mesh.xc)
Ui[:, 0] *= 1 + 0.01*torch.exp(-((xc[:, 0]-0.003)**2 + (xc[:, 1]-0.0025)**2)/(5e-4)**2)   # density pulse
dt_ex = integrators.stable_dt_explicit(op, Ui, 0.8)
dt = 20*dt_ex; T_end = 40*dt
Ue, _ = integrators.ssp_rk3(op, Ui.clone(), dt_ex, int(round(T_end/dt_ex)), print_every=0)
Ud, _ = integrators.dual_time(op, Ui.clone(), dt, 40, inner=30, cfl_pseudo=10.0, sweeps=6, print_every=0)
d = (Ud - Ue)[:, 0].abs().max().item(); ref = (Ue - Ui)[:, 0].abs().max().item()
print(f"dt_explicit={dt_ex:.2e}  dt_dual={dt:.2e}  T_end={T_end:.2e}\n"
      f"max|rho_dual - rho_RK3| = {d:.3e}   (pulse change over run = {ref:.3e}, pulse amp = {1.16*0.01:.3e})")
