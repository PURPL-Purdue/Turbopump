import numpy as np
from scipy.optimize import least_squares


def _geometry_for_loss(rotor, beta_metal_2, cache, use_geometry, approx_t_max, approx_A_t, params):
    """Return (t_max, A_t). Cheap approximations unless use_geometry=True."""
    if not use_geometry:
        return approx_t_max, approx_A_t

    key = round(float(beta_metal_2), 2)          # geometry only depends on the inlet metal angle here
    if key in cache:
        return cache[key]

    x_lower, y_lower, x_upper, y_upper, distances, _ = tbg.compute_geometry(
        rotor.c, beta_metal_2,
        rotor.sub_params["target_distance"],
        rotor.blade_spacing,
        rotor.sub_params["rounds"],
        output_excel=False, output_path=None,
    )
    xl, yl = x_lower * rotor.c, y_lower * rotor.c
    xu, yu = x_upper * rotor.c, y_upper * rotor.c

    # same LE/TE rounding re-assignment as in the main script
    i_max, i_min = np.argmax(xu), np.argmin(xu)
    le_x, te_x = np.flipud(xu[:i_min]), np.flipud(xu[i_max:])
    le_y, te_y = np.flipud(yu[:i_min]), np.flipud(yu[i_max:])
    xu, yu = xu[i_min:i_max], yu[i_min:i_max]
    xl = np.concatenate((le_x, xl, te_x))
    yl = np.concatenate((le_y, yl, te_y))

    xs = np.linspace(0, rotor.c, 100)
    t_max = float(np.max(np.interp(xs, xu, yu) - np.interp(xs, xl, yl)))
    A_t = float(distances[-1] * rotor.c)
    cache[key] = (t_max, A_t)
    return t_max, A_t


def solve_stage(
    stator, rotor, params, ko_data, *,
    impulse=True,
    free_P3=False,            # allow P3 to be adjusted
    free_beta3=False,         # allow beta3 to be adjusted (ignored/forced False if impulse)
    use_geometry=False,       # True = run compute_geometry each eval, False = approximate t_max / A_t
    approx_t_max=0.0035,      # [m]
    approx_A_t=0.0028,        # [m^2 as in your printout]
    alpha0=70.0, beta0=70.0, Y_R0=1.4,
    P3_0=None,                # default: stator.design_state.P2
    power_band=(1.0, 1.3),    # multiples of target power
    alpha_bounds=(40.0, 85.0), beta_bounds=(40.0, 85.0), Y_bounds=(0.0, 5.0),
    P3_bounds_frac=(0.5, 1.0),  # fraction of P2
    tol_Y=1e-3, tol_mdot=1e-4,
    max_nfev=60, verbose=True,
):
    ds = stator.design_state
    P2 = ds.P2
    P3_0 = P2 if P3_0 is None else P3_0
    P_t_kW = rotor.sub_params["target_shaft_power_kW"]
    lo_kW, hi_kW = P_t_kW * power_band[0], P_t_kW * power_band[1]

    if impulse and free_beta3:
        print("[solve_stage] impulse=True -> beta3 is set by the velocity triangle; holding beta3 fixed.")
        free_beta3 = False

    # ---- one-time rotor setup (same as your script) ----
    rotor.sub_params["target_distance"] = params['T_target_passage_dist']
    rotor.sub_params["rounds"] = params['T_rounds'] * params['cm_to_m'] / rotor.c
    rotor.sub_params["te_thickness"] = rotor.sub_params["rounds"] * 2 * rotor.c

    # ---- variable vector bookkeeping ----
    names = ["alpha2", "Y_R"]
    x0 = [alpha0, Y_R0]
    lb = [alpha_bounds[0], Y_bounds[0]]
    ub = [alpha_bounds[1], Y_bounds[1]]
    if free_P3:
        names.append("P3"); x0.append(P3_0)
        lb.append(P3_bounds_frac[0] * P2); ub.append(P3_bounds_frac[1] * P2)
    if free_beta3:
        names.append("beta3"); x0.append(beta0)
        lb.append(beta_bounds[0]); ub.append(beta_bounds[1])
    x0 = np.array(x0, float)

    def unpack(x):
        d = dict(zip(names, x))
        return (d["alpha2"], d["Y_R"],
                d.get("P3", P3_0), d.get("beta3", beta0))

    geom_cache, history, counter = {}, [], {"n": 0}

    def evaluate(x):
        alpha, Y_R, P3, beta3 = unpack(x)

        # areas depend on alpha (as in your script)
        stator.area_1 = stator.sub_params["effective_nozzle"].A_exit / np.cos(np.radians(alpha))
        stator.area_2 = stator.area_1
        rotor.area_2 = stator.area_2
        rotor.area_3 = rotor.area_2

        stage = tc.Stage(
            stator=stator, rotor=rotor,
            alpha2_deg=alpha, beta3_deg=beta3,
            rpm=params['T_design_rpm'],
            Y_N=0.0, Y_R=Y_R,
            P01=ds.P01, T01=ds.T01,
            P2=ds.P2, P3=P3,
            gamma=ds.gamma_2, R=ds.R_2, cp=ds.c_p_2,
        )
        res = sa._stage_eval_reduced(stage, impulse=impulse)
        rs, ss = res.rotor_state, res.stator_state

        # metal inlet angle follows the current relative flow angle
        rotor.beta_metal_2 = rs.beta2
        rotor.beta_metal_3 = rs.beta3
        t_max, A_t = _geometry_for_loss(rotor, rs.beta2, geom_cache, use_geometry,
                                        approx_t_max, approx_A_t, params)

        rho_2 = stage.P2 / (stage.R * ss.T2)
        Re_ax = rho_2 * rs.w2 * rotor.c / stator.sub_params["viscosity"]

        ko = sa.nasa_kacker_okapuu_loss(
            ko_data=ko_data, Re=Re_ax,
            M_in=rs.M2_rel, M_out=rs.M3_rel,
            alpha_in_deg=rs.beta2, alpha_out_deg=rs.beta3,
            beta_in_deg=rs.beta2, beta_out_deg=rs.beta3,
            t_max=t_max, A_t=A_t,
            chord=rotor.c, axial_chord=rotor.c, pitch=rotor.pitch,
            k=rotor.sub_params["tip_clearance"],
            te_thickness=rotor.sub_params["te_thickness"],
            height=rotor.h,
            P_in=rs.P2, P_out=rs.P3,
            gamma=stage.gamma,
            rH_rT=rotor.r_hub_1 / rotor.r_2,
            shrouded=False, use_CFM=False, row='rotor', debug=False,
        )
        return stage, res, ko

    def residuals_from(res, ko, Y_R):
        p_kW = res.power / 1e3
        r_Y = ko.Y - Y_R
        r_m = res.mdot_diff / res.mdot
        if p_kW < lo_kW:
            r_p = (lo_kW - p_kW) / P_t_kW
        elif p_kW > hi_kW:
            r_p = (p_kW - hi_kW) / P_t_kW
        else:
            r_p = 0.0
        return np.array([r_Y, r_m, r_p]), p_kW

    header = (f"{'it':>3} {'alpha2':>7} {'beta3':>7} {'P3[kPa]':>8} {'P01/P3':>7} {'P2/P3':>6} "
              f"{'Y_R':>7} {'Y_KO':>7} {'dY':>9} {'mdot_d/m':>9} {'work[kJ/kg]':>11} "
              f"{'P[kW]':>8} {'P/Pt':>5} {'eta_tt':>6}")

    def fun(x):
        counter["n"] += 1
        try:
            stage, res, ko = evaluate(x)
            r, p_kW = residuals_from(res, ko, x[1])
        except Exception as e:                      # infeasible point -> big penalty
            if verbose:
                print(f"{counter['n']:>3}  evaluation failed at x={np.round(x, 4)}: {type(e).__name__}: {e}")
            return np.full(3, 1e3)
        alpha, Y_R, P3, beta3 = unpack(x)
        rs = res.rotor_state
        row = dict(it=counter["n"], alpha2=alpha, beta3=rs.beta3, P3=P3, Y_R=Y_R, Y_KO=ko.Y,
                   dY=r[0], mdot_rel=r[1], work=res.work, power_kW=p_kW, eta_tt=res.eta_tt)
        history.append(row)
        if verbose:
            if (counter["n"] - 1) % 20 == 0:
                print(header)
            print(f"{counter['n']:>3} {alpha:7.3f} {abs(rs.beta3):7.3f} {P3/1e3:8.2f} "
                  f"{ds.P01/P3:7.3f} {P2/P3:6.3f} {Y_R:7.4f} {ko.Y:7.4f} {r[0]:9.2e} {r[1]:9.2e} "
                  f"{res.work/1e3:11.2f} {p_kW:8.2f} {p_kW/P_t_kW:5.2f} {res.eta_tt:6.3f}")
        return r

    def jac(x):
        """Forward-difference Jacobian; evaluated quietly so the table shows only real iterates."""
        v_saved, counter_saved = verbose, counter["n"]
        f0 = np.zeros(3)
        def quiet(xx):
            try:
                _, res, ko = evaluate(xx)
                return residuals_from(res, ko, xx[1])[0]
            except Exception:
                return np.full(3, 1e3)
        f0 = quiet(x)
        J = np.zeros((3, len(x)))
        for i in range(len(x)):
            h = 1e-4 * max(abs(x[i]), 1.0)
            xp = x.copy()
            xp[i] += h if x[i] + h <= ub[i] else -h
            J[:, i] = (quiet(xp) - f0) / (xp[i] - x[i])
        counter["n"] = counter_saved
        return J

    if verbose:
        print(f"Target power {P_t_kW:.2f} kW, accepted band [{lo_kW:.2f}, {hi_kW:.2f}] kW | "
              f"free vars: {names} | impulse={impulse} | geometry={'computed' if use_geometry else 'approx'}")

    sol = least_squares(fun, x0, jac=jac, bounds=(lb, ub),
                        x_scale=np.array([10.0, 1.0] + ([0.1 * P2] if free_P3 else []) +
                                         ([10.0] if free_beta3 else [])),
                        max_nfev=max_nfev, xtol=1e-10, ftol=1e-10, gtol=1e-10)

    # final evaluation at the solution
    stage, res, ko = evaluate(sol.x)
    r, p_kW = residuals_from(res, ko, sol.x[1])
    converged = (abs(r[0]) < tol_Y) and (abs(r[1]) < tol_mdot) and (lo_kW <= p_kW <= hi_kW)

    if verbose:
        print("\n" + ("CONVERGED" if converged else "NOT CONVERGED (best point shown)"))
        print(f"  {dict(zip(names, np.round(sol.x, 5)))}")
        print(f"  Y_KO={ko.Y:.4f}  dY={r[0]:.2e}  mdot_diff/mdot={r[1]:.2e}  "
              f"power={p_kW:.2f} kW ({p_kW/P_t_kW:.2f}x target)")
        if not converged:
            print("  Hint: with only alpha2 and Y_R free you have 2 unknowns for 3 conditions; "
                  "try free_P3=True (or free_beta3=True when impulse=False), or widen the bounds.")

    return dict(stage=stage, result=res, ko_loss=ko, x=dict(zip(names, sol.x)),
                converged=converged, history=history, solver=sol)

