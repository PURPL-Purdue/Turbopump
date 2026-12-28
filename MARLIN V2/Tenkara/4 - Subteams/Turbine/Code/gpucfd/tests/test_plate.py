"""Flat plate: laminar vs Blasius (Cf = 0.664/sqrt(Re_x)) or SST vs turbulent correlation."""
import sys, time, math, numpy as np, torch, os
# sys.path.insert(0, "/home/claude/gpucfd"); sys.path.insert(0, "/home/claude/gpucfd/tests")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gpucfd import Gas, Mesh, SpatialOperator, bc, integrators, io, turbulence as tb
from make_plate_mesh import make_plate_mesh
torch.set_default_dtype(torch.float64)
model = sys.argv[1]; iters = int(sys.argv[2]); L = float(sys.argv[3]); first = float(sys.argv[4]); ny = int(sys.argv[5])
make_plate_mesh("/tmp/plate_t.msh", L=L, H=L if model=="laminar" else 0.5*L, x_up=0.2*L, x_down=0.5*L,
                nx_up=12, nx_plate=50, nx_down=16, ny=ny, first=first)
mesh = Mesh.from_msh("/tmp/plate_t.msh")
gas = Gas()
p, T, M = 1e5, 300.0, 0.3
rho = p/(gas.R*T); a = (gas.gamma*gas.R*T)**0.5; U0 = M*a; mu = gas.mu(torch.tensor(T)).item()
f = 1+0.2*M*M; p0 = p*f**3.5; T0 = T*f
k_in, w_in = tb.sst_freestream(U0, rho, mu, Tu=0.001, mu_ratio=1.0) if model=="sst" else (1e-6, 1.0)
if model == "sst": k_in, w_in = 1e-6*a*a, 5*U0/L   # NASA TMR flat-plate freestream
bcs = {"inlet": bc.SubsonicInlet(p0, T0, 0.0, k_in, w_in), "outlet": bc.PressureOutlet(p), "wall": bc.Wall("noslip")}
import os; op = SpatialOperator(mesh, gas, bcs, model=model, device="cpu", limiter_K=float(os.environ.get("LK","0.05")))
U = op.initial_state(rho, U0, 0.0, p, k_in, w_in)
t0 = time.time()
U, hist = integrators.steady(op, U, n_iter=iters, cfl_start=2.0, cfl_max=30.0, cfl_ramp_iters=iters//4,
                             sweeps=8, tol_drop=8, print_every=max(1, iters//10))
print("time/iter: %.3fs" % ((time.time()-t0)/iters))
wd = io.wall_data(op, U, "wall")
x, tau, yp = wd["x"], wd["tau_w"], wd["yplus"]
sel = (x > 0.15*L) & (x < 0.95*L)
# lower-side wall faces and upper-side are symmetric; average by x-bins
cf = 2*tau/(rho*U0**2); Rex = rho*U0*x/mu
for xi in [0.2, 0.4, 0.6, 0.8, 0.95]:
    m_ = np.abs(x - xi*L) < 0.03*L
    if model == "laminar":
        ref = 0.664/np.sqrt(rho*U0*xi*L/mu)
    else:
        ref = 0.0576*(rho*U0*xi*L/mu)**-0.2     # flat-plate turbulent correlation (approx.)
    print(f"x/L={xi:4.2f}  Cf = {cf[m_].mean():.5f}   reference = {ref:.5f}   ratio = {cf[m_].mean()/ref:.3f}")
print("y+ (max, mean over plate):", yp[sel].max(), yp[sel].mean())
W = op.aux["W"].cpu().numpy(); xc = mesh.xc
print("edge velocity (cells with y in 1.3-1.8 mm above plate mid-line):")
ymid = (0.5*L if model=="laminar" else 0.25*L)
for xi in [-0.1, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2]:
    m_ = (np.abs(xc[:,0]-xi*L) < 0.02*L) & (xc[:,1] < ymid) & (ymid - xc[:,1] > 0.15*ymid) & (ymid - xc[:,1] < 0.25*ymid)
    print(f"  x/L={xi:5.2f} Ue={W[m_,1].mean():7.2f}  p={W[m_,3].mean():9.1f}")
Ue = W[(np.abs(xc[:,0]-0.0)<0.02*L)&(xc[:,1]<ymid)&(ymid-xc[:,1]>0.15*ymid)&(ymid-xc[:,1]<0.25*ymid),1].mean()
print("Cf ratio using plate-leading-edge Ue:")
for xi in [0.2,0.4,0.6,0.8,0.95]:
    m_ = np.abs(x - xi*L) < 0.03*L
    Uloc = W[(np.abs(xc[:,0]-xi*L)<0.02*L)&(xc[:,1]<ymid)&(ymid-xc[:,1]>0.15*ymid)&(ymid-xc[:,1]<0.25*ymid),1].mean()
    cfl_ = 2*tau[m_].mean()/(rho*Uloc**2); print(f"  x/L={xi}: Cf(Ue_local)={cfl_:.5f} ref(Ue_local)={0.664/np.sqrt(rho*Uloc*xi*L/mu):.5f} ratio={cfl_/(0.664/np.sqrt(rho*Uloc*xi*L/mu)):.3f}")
if model == "sst":
    a = op.aux; mu_ = a["mu"].cpu().numpy(); mut_ = a["mut"].cpu().numpy(); F1_ = a["F1"].cpu().numpy()
    m_ = (np.abs(xc[:,0]-0.6*L) < 0.012*L) & (xc[:,1] < ymid)
    idx = np.where(m_)[0]; idx = idx[np.argsort(-xc[idx,1])]       # from wall (top of lower half) outward
    print("profile x=0.6L: y[m]  u  k  omega  mut/mu  F1")
    for i in idx[[0,2,4,6,8,10,12,14,16,18,20,24,28,32,36]]:
        print(f"  {ymid-xc[i,1]:.3e} {W[i,1]:7.2f} {W[i,4]:.3e} {W[i,5]:.3e} {mut_[i]/mu_[i]:9.3f} {F1_[i]:.2f}")
