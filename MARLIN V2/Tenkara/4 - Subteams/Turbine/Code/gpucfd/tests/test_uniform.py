import sys, time, torch
sys.path.insert(0, "/home/claude/gpucfd")
from gpucfd import Gas, Mesh, SpatialOperator, bc
torch.set_default_dtype(torch.float64)
mesh = Mesh.from_msh("/home/claude/gpucfd/tests/plate.msh")
gas = Gas()
p, T, M = 1e5, 300.0, 0.3
rho = p/(gas.R*T); a = (gas.gamma*gas.R*T)**0.5; U0 = M*a
# Euler, slip wall: uniform flow parallel to plate must be preserved to machine precision
bcs = {"inlet": bc.SupersonicInlet(rho, U0, 0.0, p, 1e-3, 1.0), "outlet": bc.Extrapolate(),
       "periodic_bottom": None, "periodic_top": None, "wall": bc.Wall("slip")}
bcs = {k: v for k, v in bcs.items() if v is not None}
op = SpatialOperator(mesh, gas, bcs, model="euler", device="cpu")
U = op.initial_state(rho, U0, 0.0, p)
r = op.rhs(U)
print("uniform-flow |rhs|max:", r[:, :4].abs().max().item(), " (scale", (rho*U0**2/0.01), ")")
