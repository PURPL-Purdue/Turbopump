# Where every number comes from

Path: **CEA sizing → contour → wall temp solver → channel solver** (IPA / LOX).

**How to read the tables**

- **In code** is the variable or function name. Search for it in the file named in the section heading.
- **Source** is one of:
  - **Book**: Heister et al., *Rocket Propulsion*. I checked the page against the PDF in `reference/`.
  - **You**: in your own first commit, before Claude touched the repo.
  - **No source**: someone picked it, possibly Claude, and nothing backs it up. **This needs your decision.**
  - **CEA** or **thermo**: output of that library.
  - **Math**: follows directly from the rows above it.

---

## 1. Engine inputs: `regen.yaml` (`engine`, `chamber`, `contour`), read by `engine/engine_inputs.py`

Values updated 2026-11-21 to match `regen.yaml`. Where a value changed after Oct 11, the note says so. The reason for those changes wasn't written down.

| In code | Value | Source | Note |
|---|---|---|---|
| `reac_names` | IPA / LOX | You | |
| `T_reactant` | fuel 293 K, LOX 90.17 K | You | 90.17 K is LOX's boiling point. In reality the fuel reaches the injector hot from the jacket (~500 K), not at 293 K. |
| `fuel_dH_vap` | 45.5 kJ/mol = 7.57e5 J/kg | NIST WebBook | IPA heat of vaporization (ΔHf gas −272.6, liquid −318.1 kJ/mol). Subtracted in `_solve()` because CEA's library only has IPA as a gas. Without it Tc is 30–115 K too high. |
| `F_target_lbf` | 1500 lbf | You | Only printed for comparison. Nothing is sized to it. |
| `p0_psi` | 440 psi | You | What the heatsink engine runs at right now. |
| `pa_psi` | 18 psi | You (commit msg) | Pulled from heatsink engine parameters. |
| `OF` | 1.0 | You (PLAN.md locked decision) | Matches the turbopump sizing point. Was 1.5. |
| `m_dot_pump_max` | 1.9 kg/s per propellant | You (PLAN.md locked decision) | Was 2.0. |
| `c_star_eff` | 0.875 | **Prior test data** | Book p.328 says ~95% is typical for LOX/RP, so this is low. |
| `c_thrust_eff` | 0.97 | **Quick lookup** | Book p.328: 97–99% for large nozzles, "low 90s" for small engines. |
| `contraction_ratio` | 6 | **No source** | You started at 4. It later became 5, then 9, then 6. Book p.305: anything from 1.3 to 10, with small engines toward 10. |
| `lstar` | 1.3 m | You | You said it came from a paper. **Add which one.** Book Table 8.1 gives LOX/RP-1 1.0–1.3 m and doesn't list IPA. |
| `theta_conv_deg` | 30° | **No source** | |
| `bell_percent` | 80 | You | Chosen 2026-11-21 in place of the 15° cone. Heister §4.3 p.99 describes the Rao bell and what "80%" means, but doesn't say 80% is the standard choice. See section 4. |
| `R_conv_over_Rt` | 1.5 | Huzel & Huang / NASA SP-8087 / RPA practice | Cylinder→cone shoulder blend fillet radius (`R_conv = 1.5 Rt ≈ 35.2 mm`; `0` reproduces the old sharp corner). Prevents coolant flow separation on the outward 30° turn and eliminates the hot-wall corner stress riser. |
| `R_up_over_Rt` | 1.65 | **No source** | Was 1.5 on Oct 11. The code comment says Huzel & Huang. I couldn't check: that book isn't in `reference/`. |
| `R_down_over_Rt` | 0.382 | **No source** | The code comment says Rao. I couldn't check it. The team's bell script uses the same 0.382 Rt. |

## 2. CEA settings: `engine/cea_interface.py`

The library is `cea` 3.3.4 (NASA CEA). Its chemistry and transport data are its own.

| What | Setting | Source | Note |
|---|---|---|---|
| Combustor | infinite-area | CEA default | Never set explicitly in our code |
| Nozzle expansion | shifting equilibrium | CEA default | So T, Mach, γ, c*, Cf and ε are all equilibrium values |
| Exit plane | where pressure = `pa_psi` | Math | |
| cp and Pr fed to Bartz | **frozen** values | **No source** | A code comment claims Bartz and Huzel & Huang use frozen properties. Not verified. |
| Unit conversions | bar→Pa, millipoise→Pa·s, kJ→J | Math | Checked |

## 3. Engine sizing: `size_engine()` in `engine/cea_interface.py`

| Step | Equation | Source |
|---|---|---|
| Mass flow | O/F ≥ 1, so oxidizer is pump-limited: `ṁ_ox = m_dot_pump_max` (1.9), `ṁ_f = ṁ_ox / OF` | You |
| Real c* | `c* = c*_CEA × c_star_eff` | Math |
| Real Cf | `Cf = Cf_CEA × c_thrust_eff` | Math |
| Throat area | `At = ṁ c* / p0` | Book Eq 8.44, p.328 |
| Exit area | `Ae = ε At` (ε from CEA) | CEA |
| Chamber area | `Ac = CR × At` | Book Eq 8.45, p.328 |
| Chamber volume | `Vc = L* × At` | Book Eq 8.24, p.304 |
| Thrust | `F = Cf p0 At` | Math. Printed only. Comes out at 1549 lbf. |

Current results (2026-12-23, O/F 1.0): Rt 22.85 mm, Rc 55.98 mm, Re 45.05 mm (ε 3.886), ṁ_fuel 1.9 kg/s, T0 2015 K.

## 4. Contour: `build_contour()` in `engine/contour.py`

| What | Source | Note |
|---|---|---|
| Chamber shape: cylinder, `R_conv` shoulder blend (`1.5 Rt`), 30° cone, upstream throat arc, throat | Huzel & Huang / NASA SP-8087 / RPA practice | Tangent circular blend (`R_conv = R_conv_over_Rt * Rt`, centred at `(x0, Rc - R_conv)`) eliminates the sharp cylinder→cone corner on both hot wall and coolant channel (`R_conv_over_Rt: 0` restores the sharp corner). |
| Cylinder length set so the injector→throat volume equals `Vc` | Math | Includes the shoulder blend arc, straight cone frustum, and upstream throat arc so `V_chamber = L* × At` stays exact. |
| Divergent: 0.382 Rt arc to θn, then a parabola to the exit at θe | Book §4.3 p.99 | Rao's approximate method: a parabola from the end of the downstream throat arc (at θn) to the exit (at θe) |
| Parabola drawn as a quadratic Bézier N→Q→E, Q where the two end tangents cross | Team code, `engine/rao_bell.py` `bell_nozzle()` | That script cites the Aspire Space note "The Thrust Optimised Parabolic Nozzle" (eqns 2–10). The note isn't in `reference/` and hasn't been checked. A quadratic Bézier is a parabola, so this matches the book's description. |
| θn, θe from a table of (ε, bell %) | Team code, `find_wall_angles()` | Said to be read off Rao (1958) charts. **Not checked against Rao.** At ε 4.079 and 80%, interpolating between ε 4 and 5 gives θn 21.62°, θe 13.92°. The table starts at ε 4. Below that it uses the ε 4 values without warning. Its 60% row is non-monotonic (θn drops at ε 50), which looks like a typo. |
| Bell exit at x = 0.8 (√ε − 1) Rt / tan 15° past the throat | Book p.99 | 80% of the length of a 15° cone with the same ε. Comes out to 70.38 mm, against about 88 mm for the old 15° cone. |
| 500 stations along the length | Book p.213 | "at least 100 points" |
| `output/contour.dxf` | Math | The wall as exact entities (lines, shoulder blend arc, throat arcs, degree-2 spline with control points N, Q, E), mm. The channel floor, channel top, and outer jacket (`OUTER_WALL`, when `t_jacket_mm > 0`) are offset **perpendicular** to the wall by `t_w`, `t_w + h(x)`, and `t_w + h(x) + t_jacket`. Floor lines and arcs are exact (concentric `R_conv + t_w` on the shoulder, `R_up - t_w` and `R_dn - t_w` at the throat); the bell floor, `CHANNEL_TOP`, and `OUTER_WALL` are fitted splines. The only CAD export: the radial-offset `channel_heights.csv` and NX `.dat` point files were removed 2026-11-27 after the DXF import into NX worked. The solver's heated width `b = 2π(r + t_w)/N` is still radial. |
| `output/channel_section.dxf` | Math | 3D `LINE` sketch (mm) directly on the injector-face YZ plane (`X = 0`, `Y = radial`, `Z = circumferential`, meeting `contour.dxf`'s `CHANNEL_FLOOR` at `(0, Rc + t_w, 0)`): closed 4-line `CHANNEL_CUTTER` (`w` wide along Z, bottom at `Rc + t_w`, height `max(h) + 4 mm`), radial `CENTERLINE`, and `±180°/N` `SECTOR_WEDGE` lines for 1-channel periodic CHT. |

## 5. Gas-side heat transfer: `heat_transfer/gas_side.py`

| In code | Equation | Source | Note |
|---|---|---|---|
| `gas_environment()` | Gas state along the nozzle from CEA at A/At = (r/Rt)² | CEA | |
| `recovery_temperature()` | `T_r = T (1 + r (γ−1)/2 M²)` | Book Eq 6.15, p.196 | |
| same | recovery factor `r = Pr^(1/3)` | Book Table 6.2, p.196 | Turbulent boundary layer |
| `station_fluxes()` | `q = h_g (T_r − T_wg)` | Book Eq 6.16, p.196 | |
| `bartz_hg()` | Bartz 1957 | Book Eq 6.13, p.195 | |
| `bartz_hg()` | `T_am = (T + T_wg)/2` | Book p.195 | |
| `bartz_hg()` | density ratio `ρ_am/ρ = T/T_am` | **No source** | The book doesn't say how to evaluate this. Assumes ideal gas. |
| `bartz_hg()` | viscosity ratio `μ_am/μ0 = (T_am/T0)^ω`, ω fitted to CEA data | **No source** | The book doesn't say how to evaluate this either |
| `gas["G"]` | `ρV = ṁ / (π r²)` | Math | |
| gas temperature | ideal CEA, not reduced by `c_star_eff` | **No source** | Conservative: the gas is hotter than it would be with the efficiency applied |
| `output/gas_bc_fluent.csv` (`write_gas_bc_fluent()` in `util/export.py`) | h_g, T_r, 1D q and T_wg per station at `(x, 0, r)`, m | Format: Fluent User's Guide 2026 R1 §8.9.2.2 (CSV profiles) | Export only, no new physics. h_g is at the converged 1D T_wg (through T_am), so it's only exact for that wall temperature. With `conduction_2d` on, h_g, q and T_wg are averages over the channel pitch, not the peak. Coordinates on XZ plane `(x, 0, r)` to match `scripts/build_regen_sector.py` (`+Z` radial outward). |
| `output/gas_bc_bartz.csv` (`write_gas_bc_bartz_fluent()` in `util/export.py`, `bartz_href()` in `heat_transfer/gas_side.py`) | `h-ref`, `t-inf`, `t-r` per station at `(x, 0, r)`, m (profile `gas-bartz`) | Exact algebraic factoring of Bartz Eq. 6.13 (`h_g(T_w) = h_ref * (T_am/T0)^(-(0.8 - 0.2*omega))`, scaled by `hg_margin`) | Lets Fluent evaluate live wall-temperature-coupled Bartz `h_g(T_w)` directly via a Named Expression without freezing `h_g` at the 1D `T_wg`. Coordinates on XZ plane `(x, 0, r)` to match `regen_sector.dsco`. |

## 6. IPA properties: `coolant/ipa_props.py`

Comes from the `thermo` Python package (Caleb Bell). It is tabulated at 850 psi from 270 to 480 K. Above 480 K the 480 K values are reused.

`thermo` picks a published correlation for each property:

| Property | Correlation `thermo` uses | Valid up to | We use it up to |
|---|---|---|---|
| density | DIPPR (Perry's Handbook 8th ed.) | 508 K | 480 K |
| **viscosity** | **DIPPR (Perry's 8th ed.)** | **355 K** | **480 K: everything above 355 K is extrapolated** |
| conductivity | thermo's own 2023 fit | 470 K | 480 K |
| cp | Zabransky | 473 K | 480 K |

Also:

- The code claims the table was "checked against handbook values". It doesn't say which handbook.
- IPA's critical point is 508 K and 691 psi. The jacket runs at 850 → ~717 psi, which is above the critical pressure. So near 508 K, IPA isn't a normal liquid, and none of these correlations apply.

### 6a. Extended IPA properties: `coolant/ipa_gemini.py` (`jacket.coolant: ipa_gemini`)

Generated by `coolant/data/make_ipa_gemini.py` into `coolant/data/ipa_gemini.csv` (450 rows; SHA-256 verifiable via `python coolant/data/make_ipa_gemini.py --check`), extending Section 7.1 of `../reports/Isopropyl Alcohol Regenerative Cooling Dataset 2.pdf` with (1) 1 K grid refinement across 500–530 K (`270–460 K` in 10 K, `470–495 K` in 5 K, `500–530 K` in 1 K, `535–540 K` in 5 K, `550–850 K` in 10 K) on five supercritical isobars (`5.00, 5.25, 5.50, 5.75, 6.00 MPa`; `Pc = 4.762 MPa`), and (2) a hybrid liquid-to-supercritical viscosity upgrade below `430 K` (`DIPPR Eq. 101 + Lucas` blended smoothly into Chung 1988 across their natural `~415 K` crossover) to eliminate Chung's `−16%` cold-liquid bias at `293 K`. All `rho`, `cp`, `h`, `k` rows and all `mu` rows `≥ 430 K` match Section 7.2 of the report verbatim.

**All values in `coolant/data/ipa_gemini.csv` are computed** from the equations below (not direct experimental measurements). `init(p_Pa)` linearly interpolates between bracketing supercritical isobars and raises `ValueError` outside `[5.0, 6.0] MPa` (refusing to clamp or interpolate across `Pc`).

| Property | Model / source (computed) | Validated range (`*_extrap == "no"`) | Known deviations & caveats |
|---|---|---|---|
| `rho`, `cp`, `h` | VT-PR-MC EOS (Cheméo RefData `24-809-7`, `chemeo.com/refdata/24-809-7`) + DIPPR Eq. 107 ideal-gas `cp` (Perry's 9th ed., Table 2-155, Compound 297); `h` anchored to `200 kJ/kg` at sat. liq. `273.15 K` | `280–508 K` (subcritical VT-PR-MC fit; experimental EOS data exist up to `600 K`, zero experimental 2-propanol EOS data `> 600 K`) | Against Yang et al. (2026, DOI `10.1021/acs.jced.6c00075`), `cp` is `+12%` at `480 K` and `+21%` at `500 K`. Against Scalabrin & Stringari (2009, DOI `10.1063/1.3112608`), `rho` is `−5%` to `−6%` over `450–505 K` and `~10–15%` right at `T_pc`. |
| `mu` | Hybrid liquid-to-supercritical: `T ≤ 390 K` DIPPR Eq. 101 liquid `mu` + DIPPR Eq. 101 `Psat` (Perry's 8th ed.) with Lucas (1981) high-P correction (Reid, Prausnitz & Poling, 4th ed.); `390–430 K` `C¹` cosine blend in `ln(mu)` across natural `~415 K` crossover; `T ≥ 430 K` Full Chung, Ajlan, Lee & Starling (1988, *Ind. Eng. Chem. Res.* 27(4):671–679) dense-fluid viscosity (`kappa = 0.143`) | `290–400 K` on 10 K grid (`290–403 K` underlying check vs. Pang et al. 2007 & Kerscher et al. 2024) | Continuous across `T_pc` (no dilute-gas step), strictly monotonic in `T` (`270–530 K`) and `P` (`5–6 MPa`). Cold liquid now matches Pang (2007) / Kerscher (2024) within `−2.3%` to `+1.4%` over `293–353 K` (eliminating Chung's `−16%` bias at `293 K`, which previously underpredicted nozzle transition `max T_wl` by `~47 K`), and agrees with `thermo` (`ipa_props.py`) within `<0.2%` below `390 K`. Above `403 K` extrapolated (`−9%` to `−11%` at `403 K` vs. Kerscher 2024). |
| `k` | Polar-Calibrated Stiel & Thodos (1964, *AIChE J.* 10:26; `Zc_eff = 0.286`) excess `k` + Cheméo low-P gas `k0(T)` | `290–350 K` (anchored to NIST TDE SRD 103b, DOI `10.18434/T4Q30W`, & primary liquid data) | Continuous across `T_pc` (no dilute-gas step). Extrapolated above `350 K`. |

Additional notes:
- **Constant-pressure table:** the 1D lookup table is built once at `p_l_in`. A `~0.3 MPa` (`~45 psi`) jacket pressure drop shifts `T_pc` by `~4 K` (`~517 → ~513 K`); negligible for bulk liquid `< 480 K`, but shifts wall-side properties near `T_pc`.
- **1 K peak resolution:** refining `500–530 K` to 1 K resolves the `cp` peak (`14,998 J/kg·K` at `517 K`, `5.50 MPa`), avoiding a `−13%` to `−18%` linear-interpolation underprediction on a 5 K grid.
- **2026 citations in the Dataset 2 report:**
  - Yang, Gui, Yang, Meng & Wu (2026), *J. Chem. Eng. Data* 71(6):2594–2605 — DOI `10.1021/acs.jced.6c00075` (verified).
  - Cui, Gao, Wu & Zhao (Nov. 24, 2026), *Correlation of the Viscosity of Isopropyl Alcohol from 283 to 583 K and up to 118 MPa*, *J. Phys. Chem. Ref. Data* (AIP Publishing; published online Nov. 24, 2026; exact `10.1063/...` DOI suffix not yet indexed in search — listed as future upgrade only, **not** used in `make_ipa_gemini.py`).
  - Cheméo RefData `24-809-7` (`https://www.chemeo.com/refdata/24-809-7`) — online chemical database (no DOI).
- **Per-property warnings:** `util/report.py` reads `VALID_RANGES` directly from the CSV's `*_extrap` flags and warns whenever either bulk `T_l` or wall `T_wl` enters an extrapolated range for any property.
- **When to use which coolant:** `coolant: ipa_gemini` is now the default for both bulk liquid and supercritical / wall-side properties (cold-liquid `mu` matches `thermo` within `<0.2%` below `390 K` while staying continuous across `T_pc ≈ 517 K`); keep `coolant: ipa` (`thermo`) only for subcritical liquid-only spot checks `< 480 K`.
- **Fluent CHT 50-point table (`coolant/data/ipa_fluent_5p5MPa.csv`):** generated by `coolant/data/make_ipa_fluent.py` (verifiable via `--check`) from the exact same `make_ipa_gemini.py` equations at `5.50 MPa` (`797.7 psi`) across `270–1100 K` (50 points = Fluent's piecewise-linear cap; 1 K spacing across `512–522 K`, max linear-interpolation error vs. exact equations: `1.2%` `rho`, `3.6%` `cp`, `0.2%` `k`, `2.7%` `mu`). Extended past `850 K` to `1100 K` on the smooth supercritical gas branch (`Z ≈ 0.98–1.02`) solely to prevent Fluent wall-property clamping during CHT iterations; **zero experimental 2-propanol EOS data exist above `600 K`**, and real IPA begins thermal decomposition/coking on copper around `700–800 K`.

## 7. Coolant-side heat transfer and pressure drop: `heat_transfer/coolant_side.py`, `heat_transfer/friction.py`, `jacket/geometry.py`, `jacket/march.py`

The correlation is picked in `regen.yaml` (`jacket.coolant_htc`): `sieder_tate`, `gnielinski`, or `krasnoshchekov`. The Re check in the report uses each correlation's own lower limit.

"VDI G1" below is VDI Heat Atlas, 2nd ed. (Springer, 2010), chapter G1 "Heat Transfer in Pipe Flow" by V. Gnielinski, `reference/LB_G1 Heat Transfer in Pipe Flow.pdf`.

| In code | Equation | Source | Note |
|---|---|---|---|
| `sieder_tate()` | Sieder-Tate `Nu = a Re^m Pr^n (μ/μ_w)^b` | Book Eq 6.17, p.197 | |
| `sieder_tate()` | `a, m, n = 0.023, 0.8, 0.4` | **No source** | These are the book's **kerosene** constants (Table 6.3). IPA isn't in the table. |
| `sieder_tate()` | `b = 0.114` | Book p.197 | |
| `sieder_tate()` | properties at `(T_l + T_wl)/2` | Book p.198 | "the mean temperature, which is reflective of the average between the wall and the bulk fluid". Above ~480 K this mean is past the IPA property table, so Re and Pr use clamped values (see Problems 1-2). |
| `gnielinski_nu()` | `Nu = (ξ/8) Re Pr / (1 + 12.7 √(ξ/8) (Pr^(2/3) − 1))` | VDI G1 Eq. 26, p.696 | 2010 form (uses Re, not Re − 1000). Checked against VDI's worked example (Table 1, Eq. 37): 82.53 vs 82.57, difference is VDI rounding ξ to 0.0308. |
| `gnielinski_nu()` | local entrance factor `× [1 + (1/3)(d_i/x)^(2/3)]` | VDI G1 Eq. 28, p.696 | Only with `entrance_effects: true` (x = distance from the coolant inlet). Off: factor = 1, fully developed, same as before (Nov 24). +17% at 5 mm, +4% at 45 mm from the inlet (D_h 1.8 mm). |
| `laminar_nu()` | `Nu₁ = 4.354`, `Nu₂ = 1.302 (Re Pr d_i/x)^(1/3)`, `Nu₃ = 0.462 Pr^(1/3) (Re d_i/x)^(1/2)` | VDI G1 Eqs. 14, 15, 22, p.695 | Local, constant heat flux, velocity and temperature developing together. Pr > 0.7. |
| `laminar_nu()` | `Nu = (Nu₁³ + (Nu₂ − 1)³ + Nu₃³)^(1/3)` | VDI G1 Eq. 23, p.695 | Implemented **as printed**. The related Eq. 16 has a `+ 1` term (`Nu₁³ + 1 + (Nu₂ − 1)³`) that Eq. 23 lacks; with it, the fully developed limit is exactly 4.354; without it, 4.335. Effect ≤ 0.5%. With `entrance_effects: false` the code returns Eq. 14 (4.354) directly. |
| `laminar_nu()` | no wall-property correction | VDI G1 §3.2.3 | G1 gives none for constant heat flux (no experimental data). |
| `vdi_nu()` | `Nu = (1 − γ) Nu_lam,2300 + γ Nu_turb,10⁴`, `γ = (Re − 2300)/(10⁴ − 2300)` | VDI G1 Eqs. 29–30, p.696 | Re ≤ 2300: `laminar_nu` at Re. Re ≥ 10⁴: `gnielinski_nu`. Continuous at both ends (checked). |
| `vdi_nu()` | both ends of Eq. 29 evaluated **locally** at the station's d_i/x | **No source** (our step) | G1 writes Eq. 29 with mean (whole-tube) values (Eq. 25 / Eq. 26 with d_i/l). The march needs local h, so local Eqs. 23 and 28 are used instead. |
| `konakov_smooth_darcy()` | `ξ = (1.8 log10 Re − 1.5)^−2`, smooth pipe, Darcy | VDI G1 Eq. 27, p.696 (Konakov) | Default smooth value for `gnielinski_nu()` (`rough_gnielinski: false`). When `jacket.rough_gnielinski: true` and `eps_rough > 0`, `gnielinski_nu()` substitutes Colebrook rough Darcy `ξ = 4 * friction_factor(Re, eps/D_h)` instead; note Stimpson et al. (2016/2017, *ASME J. Turbomach.*, DOI `10.1115/1.4034555`) showed rough-Gnielinski overpredicts AM Nu (optimistic upper bound). |
| `gnielinski_nu()` | liquids: `× (Pr/Pr_w)^0.11` | VDI G1 Eq. 40, p.697 | Valid 0.1 < Pr/Pr_w < 10. Pr_w uses all properties at T_wl, so above 480 K it's from clamped values. |
| `gnielinski()` | Re, Pr, k at the bulk temperature `T_l` | VDI G1 §4.1, p.696 | G1 refers properties to the mean of inlet and outlet bulk temperature; in a station march that's the local bulk temperature. |
| `gnielinski` | turbulent part valid 10⁴ ≤ Re ≤ 10⁶, 0.1 ≤ Pr ≤ 1000; laminar part 0.7 < Pr < 1000 | VDI G1 §3.2.2, §4.1 | Laminar and transition implemented Nov 24 (`vdi_nu`), so the report no longer flags Re < 10⁴; it counts transition and laminar stations instead. `util/report.py` checks Eq. 40's `0.1 < Pr/Pr_w < 10` range; Pr and Re upper limits are not checked. |
| `filonenko_smooth_darcy()` | `ξ = (1.82 log10 Re − 1.64)^−2`, smooth pipe, Darcy | Filonenko (1954), cited in Petukhov (1970) *Adv. Heat Transf.* 6:503–564 | Smooth-pipe friction factor used inside `petukhov_kirillov_nu()`; pressure drop uses `friction_factor()` separately. |
| `petukhov_kirillov_nu()` | `Nu₀ = (ξ/8) Re Pr / (1.07 + 12.7 √(ξ/8) (Pr^(2/3) − 1))` | Petukhov & Kirillov (1958), *Teploenergetika*; Petukhov (1970) *Adv. Heat Transf.* 6 | Constant-property turbulent pipe baseline (`10⁴ ≤ Re ≤ 5×10⁶`, `0.5 ≤ Pr ≤ 2000`) used inside `krasnoshchekov()`. |
| `krasnoshchekov()` | `Nu_b = Nu₀ (ρ_w/ρ_b)^0.3 (c̄_p/c_p,b)^n`, `c̄_p = (h_w − h_b)/(T_w − T_b)` | Krasnoshchekov, Protopopov, Van & Kuraeva (1967), *Rand Report R-451-PR*, Vol. 1, pp. 26–35; reproduced in Pioro, Khartabil & Duffey (2004), *Nucl. Eng. Des.* 230:69–91, and CCSC-2010 | Supercritical / transcritical forced convection (`P > P_c`). Piecewise `n` vs `T_pc`: `0.4` for `T_w ≤ T_pc` or `T_b ≥ 1.2 T_pc`; `n₁ = 0.22 + 0.18 (T_w/T_pc)` for `T_b ≤ T_pc < T_w`; `n₁ + (5 n₁ − 2)(1 − T_b/T_pc)` for `T_pc < T_b < 1.2 T_pc`, continuous at `T_pc` and `1.2 T_pc`. Requires a supercritical coolant with `h(T)` and `T_pc()` (`ipa_gemini`). Validated on CO₂ (`8×10⁴ < Re_b < 5×10⁵`, `0.85 < Pr_b < 65`, `0.09 < ρ_w/ρ_b < 1.0`, `0.02 < c̄_p/c_p,b < 4.0`, `0.9 < T_w/T_pc < 2.5`, `q = 46–2600 kW/m²`, `L/D ≥ 15`); **not** directly fitted to IPA, and does not capture severe HTD spikes. `util/report.py` warns on `Re_b < 8×10⁴`, `ρ_w/ρ_b < 0.09`, `T_w/T_pc` outside `0.9–2.5`, `q > 2.6 MW/m²`, and `p_l_out < P_c` (or `< P_MIN_MPA`). |
| `krasnoshchekov()` low-Re fallback | `Re ≤ 2300`: VDI `laminar_nu`; `2300 < Re < 10⁴`: VDI Eq. 29–30 linear blend to `Nu₀(10⁴) · (ρ_w/ρ_b)^0.3 (c̄_p/c_p,b)^n` | **No source** (our step) | Keeps low-Re inlet stations continuous and avoids extrapolating turbulent Petukhov–Kirillov into transition/laminar flow. Report still flags `Re < 8×10⁴`. |
| `inlet_distance()` in `jacket/march.py` | x = arc length along the wall from the coolant inlet (nozzle exit for counterflow) | **No source** (our choice) | The inlet station uses half its own segment length (~5 mm), not 0, where the developing-flow terms would be infinite. Assumes heating and flow both start at the manifold. |
| `util/report.print_checks()` | warning when Re < 10,000 (both correlations) | Book p.199; VDI G1 §4.1 | |
| `channel_geometry()` | `D_h = 4A / perimeter` | Book Eq 6.18, p.198 | |
| `friction_factor()` | smooth-wall curve fits | Book Eq 6.37, p.209 | |
| `friction_factor()` | which fit to use where they overlap | **No source** | The book's ranges overlap and leave a gap |
| `advance_coolant()` | `Δp = 4 cf (ds/D_h) ρv²/2` | Book Eq 6.36, p.209 | |

## 8. The march (Book §6.5.2, p.211–213): `jacket/march.py`, `jacket/geometry.py`

| In code | What | Source | Note |
|---|---|---|---|
| `march()` | Heat balance at each station: `h_g(T_r − T_wg) = (1/t_w) ∫_{T_wl}^{T_wg} k_w(T) dT = h_l φ (T_wl − T_l)` | Book Eq 6.29, p.204 (Kirchhoff integral form for variable `k_w(T)`) | Exact piecewise-linear integral inverted in closed form (`materials.WallConductivity.solve_T_wl`); reduces identically to `k_w(T_wg − T_wl)/t_w` when `wall_material: constant`. |
| `solve_station()` | Solves for T_wg with a root-finder | Book step 4–9 | The book just says "iterate" |
| `run()` | `ṁ_chan = ṁ_fuel / N`, all fuel through the jacket | Book Eq 6.31, p.206 | |
| `channels_from_land()` | N = as many channels as fit around the throat with `land_min` between them | **No source** | The book's formula (Eq 6.30) is for brazed tubes. This rule for milled channels was made up. |
| `advance_coolant()` | Coolant heats up: `ΔT = q b ds / (ṁ cp)` | Book Eq 6.39, p.212 | |
| `channel_geometry()` | `b` (heated width per channel) measured at the channel floor radius | **No source** | Arguably it should be at the gas-side radius. The difference overstates coolant heating by ~4%. |
| `march()` | Outlet pressure = last station's static pressure | Book step 11, p.213 | |
| — | Not modelled: curvature, entrance effects, heat loss out the back | — | The book mentions all of these. Left out on purpose. |

### 8a. Fin conduction through the lands: `heat_transfer/fins.py`, `coolant_area_factor()` in `jacket/march.py`

On/off with `jacket.fin_conduction`. Off: φ = 1 and the march is the book's (checked: channel and wall temp solver output identical to before, Nov 23). "Blong" is Blong, Martinez, Heister (Purdue, 2024), "Investigation of Heat Transfer in a Water-Cooled GOx/RP-1 RDRE", `reference/investigation_of_heat_transfer_in_a_water-cooled_RDRE-DESENSITIZED-blong-2024.pdf`.

| In code | Equation | Source | Note |
|---|---|---|---|
| `fin_width()` | `w_fin = 2π(r + t_w + h_c/2)/N − w_c` | Blong Eq. 5, **interpreted** | Land width at mid-height (Blong: "width at the midpoint of the fin"). As printed, Eq. 5 reads `(r + 2π(t_w + 0.5h_c)·is_not_centerbody)/N − w_c`. Taken literally that gives −0.56 mm at our throat (r 23.45, t_w 1.0, h 2.51 mm, N 85), so the 2π is read as multiplying the whole radius: pitch circumference at mid-fin over N. For a chamber wall (not a centerbody) the flag is 1. The centerbody case isn't used here. |
| `fin_factor()` | `A_wl = dx w_c`, `A_wg = dx (w_c + w_fin)`, `A_fin = 2 dx L_fin` | Blong Eqs. 22–24 | |
| `fin_factor()` | `L_fin = h_c + w_c/2` | Blong Eq. 27 | Fin = land plus half the closeout, up to the channel centreline (symmetry line), so the tip is adiabatic. Wetted area `A_wl + A_fin` is then the whole channel perimeter. |
| `fin_efficiency()` | `η = tanh(mL)/(mL)` | Blong Eq. 25 | Adiabatic-tip straight fin (Incropera, cited by Blong) |
| `fin_efficiency()` | `m = √(2 h_l / (k_w w_fin))` | Incropera/Bergman straight fin, `m = √(hP/(kA_c))` with P = 2 dx (two wetted side faces), A_c = w_fin dx. **Deviates from Blong Eq. 26** (changed Nov 24, your approval) | Blong's `m = √(2 h_l (w_fin + dx)/(k_w dx w_fin))` counts the front and back faces of a dx-long slice of land as wetted; they're cuts through a continuous land. That term made results depend on the station count: 100 → 3000 stations took throat φ 1.81 → 1.15, max T_wg 850 → 996 K, Δp 58 → 257 psi, and as dx → 0, η → 0. Without it, results converge: φ 1.93, 850 K, Δp 46.4 → 45.7 psi over the same range. At 100 stations Blong's form gave m about 13% high. |
| `fin_factor()` | `q_l = h_l (T_wl − T_l)(η A_fin + A_wl)/A_wg`, returned as `φ = (η A_fin + A_wl)/A_wg` | Blong Eq. 21 | `station_fluxes()` uses `q_l = h_l φ (T_wl − T_l)` |
| `fins.py` | 1D fin, locally uniform `k_w` evaluated at `T_fin = 0.5 (T_wl + T_l)`, same h_l on every wetted face | Blong; `T_fin` choice from 3D CHT sidewall temperature gradient | Blong reports fins carried at least 60% of the liquid-side heat flux in his tests. Evaluating `k_w(T_fin)` (rather than hot-wall `T_wg`) captures cooler rib sidewalls on strongly temperature-dependent alloys like IN718. |
| `advance_coolant()` | coolant heating still `q b ds / (ṁ cp)` | Book Eq 6.39 | Not Blong Eq. 29 (`q dx (w_c + 2 h_c η)`). See Problems 9. |
| `fins.py` | Hand check at the throat (N 85, w 1.0 mm, T_l 314 K): h = 2.45 mm, η = 0.684, φ = 2.66, h_l φ = 46.2 kW/m²K = required | Scratch calculation, Nov 23 | Without fins the same station needs h = 0.84 mm. |
| — | Structural check (book step 12) | — | Removed. Left to FEA. |

### 8b. 2D cross-section solid conduction: `heat_transfer/conduction_2d.py`, `jacket.conduction_2d`

Opt-in (`jacket.conduction_2d: false` default in `regen.yaml`). Replaces the 1D hot-wall + Blong fin approximation in `jacket/march.py` with a steady 2D finite-volume solid conduction solve on the symmetric half-channel cross-section to capture 2D heat spreading and land-centerline hot spots (`T_wg_rib - T_wg_ch`) on low-conductivity walls such as IN718.

| In code | Equation / choice | Source | Note |
|---|---|---|---|
| `solve_2d_section()` | `∇ · (k_w(T) ∇T) = 0` on `y ∈ [0, b/2]`, `z ∈ [0, t_w + h + t_jacket]` minus channel cutout `y ∈ [0, w/2]`, `z ∈ [t_w, t_w + h]` | First-principles steady heat conduction; Cartesian half-pitch `b/2 = π(r + t_w)/N` matching `jacket/geometry.py` | Zero empirical fudge factors. Cartesian floor pitch gives an exact planar 1D limit (`land → 0`) matching `WallConductivity.solve_T_wl()` and zero stair-stepping; cylindrical divergence across `t_w` is `~1.2%` in the chamber and `~3–4%` at the throat. Conservative: against the true wedge the flat section reads 4–15 K hot on peak `T_wg` (`tests/test_conduction_2d.py fe_ref`; most at the GRCop-42 throat). |
| Kirchhoff transform | `Θ(T) = ∫ k_w(τ) dτ` maps `∇ · (k_w(T) ∇T) = 0` to `∇²Θ = 0` | Standard Kirchhoff transformation (Carslaw & Jaeger / Incropera) | Exact conservative linear interior Laplacian (banded Cholesky, `scipy.linalg.solveh_banded`) with zero interior `k(T)` linearization error; energy balance `|Q_hot − Q_wet| / Q_hot < 1e-10`. |
| Boundary conditions | Hot wall (`z = 0`): live Bartz `h_g(T_wg(y)) (T_r − T_wg(y))` (with `hg_margin`); wetted channel walls (`floor`, `sidewall`, `roof`): `h_l (T_wl − T_l)`; symmetry planes (`y = 0, b/2`) and outer jacket (`z = t_w + h + t_jacket`): adiabatic | Same correlations as the 1D march (`heat_transfer/gas_side.py`, `heat_transfer/coolant_side.py`) | `out["T_wg"]` and `out["T_wl"]` are the hottest points of the hot wall and the wetted wall; `out["h_l"]` is the wetted-area average. |
| Wall temperature used in `h_l` | Floor, sidewall and roof each get `h_l(T_l, T_face)` from their own area-averaged temperature | **Modelling choice** (you, 2026-12-22) | Not what the 1D does: it uses the floor `T_wl` for all faces. The first version used one average over the whole wetted perimeter; at the IN718 throat that is ~505 K, next to the Pr spike at `T_pc` (~517 K), though no face is there. Peak `T_wg` at the IN718 throat (82 ch): 1D 1161 K, floor rule 1164 K, per face 1167 K, perimeter average 1188 K. |
| Several solutions near `T_pc` | `h_l(T)` dips ~9% at `T_pc`, so a face there can balance at two temperatures. The hottest is returned | **Modelling choice**, conservative | Makes `T_wg` jump by ~3.6 K with channel height at one station of `inconel_design`. |
| `height_for_target_2d()` in `jacket/sizing.py` | With `conduction_2d` on, the channel solver aims the 2D peak `T_wg` at the target: 1D height search at `T_target − (2D − 1D)`, repeated until the difference settles | Numerical method, no new physics | Meets the target within 0.05 K, or sits just on the cool side of a `T_pc` jump (−2.0 K at 1 of 73 stations, `inconel_design` in IN718). |
| Against 3D CHT, solid only | CHT's own face `h` and bulk temperature as inputs: `T_wg` within 2–5 K at x = 100 mm and 4–9 K low at the throat; floor / side split within 0.5% | `../cht_runs/in718_smooth`, `../cht_runs/d1_smooth` | `tests/test_conduction_2d.py cht_solid`. |
| Against 3D CHT, coupled (`h_l` predicted) | Peak `T_wg`, CHT − 2D, 11 stations: IN718 −93 to +94 K, +43 K on the maximum; GRCop-42 −87 to +74 K, +67 K on the maximum | Same runs | **Not a validation.** The solid is right, so what is left is mostly `h_l`; 2D conduction doesn't fix it. `tests/test_conduction_2d.py cht_coupled`. |

## 9. Jacket inputs: `regen.yaml` (`jacket`), read by `jacket/jacket_inputs.py`

| In code | Value | Source | Note |
|---|---|---|---|
| `counterflow` | True (coolant enters at the nozzle exit) | **No source** | Confirm you want this |
| `p_l_in` | 797 psi | You | Your note: "pump outlet before regen cooling". Was 850 on Oct 11. |
| `T_l_in` | 293 K | **No source** | |
| `t_w` | 1.0 mm | **No source** | Was 2.0 mm, then 0.7 mm; 1.0 mm since Nov 21. |
| `t_jacket` | 4.0 mm | Hoop stress estimate | Outer closeout jacket thickness above channel top (`regen.yaml: jacket.t_jacket_mm`), used by the CAD/DXF/CSV export and by `conduction_2d`, not by the 1D march. Chosen for ~2.1× yield FS (`σ_hoop ≈ 90 MPa` vs. ~185 MPa HIP'd L-PBF GRCop-42 YS) / ~1.4× proof FS at `797 psi` and chamber `R ≈ 65.6 mm`; verify in Ansys Mechanical FEA. |
| `wall_material` | `constant` (default); tabular options `grcop42`, `in718`, `in625` in `materials/` | Primary sources below | Selects `k_w(T)` model (`materials/__init__.py`). `constant` uses `jacket.k_wall_W_mK` (default so `regen.yaml` baseline and old saved cases are unchanged). Tabular models interpolate piecewise-linearly and clamp at table endpoints (flagged in `util/report.print_checks()`). |
| `materials/data/grcop42_k.csv` | `293.15–1073.15 K`, `275.1 → 281.1 → 245.0 W/(m·K)` (9 pts) | Gradl, Protz, Ellis & Greene (NASA IAC 2019, NTRS `20190033380`, Slides 5 & 7, SLM GRCop-42 HIP); copied from `../Regen ansys/grcop_properties/GRCop42_LPBF_HIP_Master_Properties.csv` (`k_MSFC_W_mK`) | Extracted from exact PDF vector Bezier knots. NASA laser flash data stop at `705 °C` (`978.15 K`, `258.1 W/m·K`); the `800 °C` (`1073.15 K`, `245.0 W/m·K`) point is linearly extrapolated from the `600 → 705 °C` slope. |
| `materials/data/in718_k.csv` | `294.26–1366.48 K`, `11.39 → 28.70 W/(m·K)` (11 pts) | Special Metals INCONEL alloy 718 datasheet, Table 5 (wrought annealed + aged, `70–2000 °F`, `× 0.1442279` SI); copied from `../research_notes/in718_props/in718_thermal_conductivity_SI.csv` (`k_ann_aged_W_mK`) | Confirmed for heat-treated LPBF IN718 up to `400 °C` by Graham et al. (2021, INL/JOU-20-60334, `1.00–1.04×` wrought curve). |
| `materials/data/in625_k.csv` | `300–1200 K`, `9.9 → 24.0 W/(m·K)` (12 pts) | Special Metals INCONEL alloy 625 datasheet, Table 3 (wrought annealed `2100 °F`), resampled to `300–1200 K` grid in `../research_notes/in718_props/design_table_IN718_IN625.csv` (`IN625_k_WmK_wrought`) | Heat-treated LPBF IN625 measured by Graham et al. (2021, INL/JOU-20-60334) ran `1.12–1.15×` above this wrought datasheet curve up to `400 °C`. |
| `k_wall` | 284 W/m-K | Blong 2024, section on wall conduction (Fig. 4.6) | Used when `wall_material: constant`. L-PBF GRCop-42, average over Blong's observed wall temperatures (curve is fairly flat). Copper only: an Al chamber needs its own value. Was 350, 300, 320. Also used as the fin conductivity (section 8a). |
| `T_wg_allow` | 750 K | **No source** | Was 800 K, then 750 K, 700 K, back to 750 K (all Nov 21), 850 K by Nov 23, now 750 K again. Needs a GRCop-42 limit (strength/creep at temperature). |
| `T_wl_allow` | 750 K | You (PLAN.md locked decision "T_wl ≤ 750 K, IPA coking ceiling"); `../reports/Isopropyl Alcohol Regenerative Cooling Dataset 2.pdf` puts copper-catalysed IPA coking at roughly 700–800 K | Not primary data: 750 K is the middle of the report's band. Used only by the design check in `util/report.py` and as a line on the temperature plot; the march doesn't use it. `null` = no check. Added 2026-12-05. |
| `land_min` | 0.8 mm | **No source** | Should come from whoever machines or prints it |
| `fin_conduction` | true | You | Switch for section 8a. |
| `conduction_2d` | false | You | Opt-in 2D cross-section solid conduction (section 8b). `false` keeps the default 1D march and speed unchanged. When true, `fin_conduction` has no effect (the 2D solve always includes the lands). |
| `entrance_effects` | false | You | true = developing flow from the coolant inlet (VDI G1 Eqs. 23, 28, section 7); false = fully developed everywhere (laminar Nu 4.354), the pessimistic bound. |
| `rough_gnielinski` | false | You | false = smooth Konakov `ξ` in `gnielinski_nu()` (VDI G1 Eq. 27); true = Colebrook rough Darcy `ξ = 4 cf(Re, eps/D_h)` in `gnielinski_nu()` (optimistic upper bound; Stimpson et al. 2016/2017 warns rough-Gnielinski overpredicts AM channel Nu). |
| `hg_margin` | 1.3 | You | Explicit design-margin multiplier on Bartz `h_g` in `jacket/march.py` and `jacket/sizing.py` (1.0 = nominal Bartz; e.g. 1.3 for +30% margin). Carried directly into `out["h_g"]` and `output/gas_bc_fluent.csv`. |
| `eps_rough` | 0.1 mm | You (conservative choice, above Blong 2024's printed-copper value) | Blong quotes 0.0035" = 0.089 mm (Outerbody-1, AM) and 0.002" = 0.051 mm (Quadrus). 0.08 mm sits near the AM value. Vendor absolute roughness, possibly Ra rather than sand-grain. Was 0, 0.20 (Nov 21), 0.05, 0.06, 0.07, 0.08 mm (0.08 = Blong's AM value); 0.1 mm from Dec 5. Needs a printed-surface value; equivalent sand-grain roughness, not Ra. >0 switches friction to Colebrook (`fluids`, exact). |

## 10. Channel solver: `jacket/sizing.py`, run by `scripts/channel_solver.py`

| In code | What | Source | Note |
|---|---|---|---|
| `height_for_target()` | Holds T_wg at the target and solves for the channel height at each station | **No source** | Not a book method. The book only says height can vary along the length (p.211). The final heights are re-run through the normal march, so the temperatures it reports are from the book procedure. |
| `height_for_target()` | Picks the tallest height that meets the target | **No source** | Tallest = lowest pressure drop |
| `height_for_target()` | Condition `h_l(h) φ(h) = q/(T_wl − T_l)`; scans `N_SCAN = 60` log-spaced heights, takes the tallest that meets it, refines with brentq between that point and the next | **No source** | Needed with fins: `h_l φ` can peak inside the range, so a single bracket on [h_min, h_max] isn't safe. With fins off the result matches the old single brentq (station table identical). |
| `height_for_target()` | Status `best`: no height meets the target, the peak of `h_l φ` is used | **No source** | Only possible with fins on |
| `T_wg_target` | 750 K | **No source** | Same as `T_wg_allow` (`null` in regen.yaml) |
| `w_chan` | 1.5 mm | You (PLAN.md locked decision) | Was 2.0 mm, then 0.5 mm, then 1.0 mm (Nov 21). |
| `N_channels` | None = use `channels_from_land()` | **No source** | See section 8 |
| `h_min`, `h_max` | 1.5 mm, 4.0 mm | You | `h_min = 1.5 mm` is a preliminary LPBF depowdering choice (confirm against print vendor min-channel spec). `h_max = 4.0 mm` (down from 8.0 mm after a Fluent CHT separation bubble) lowers the expansion ratio (`AR <= 2.67`) and chamber OD at modest `Δp` cost (~37 psi); actual attachment is verified in Fluent CHT. |
| `max_expand_deg` | 7.0° | Rule of thumb (Kline, Abbott & Fox 1959, *ASME J. Basic Eng.* 81:321–331; Reneau, Johnston & Kline 1967, *ASME J. Basic Eng.* 89:141–150); validated by Fluent CHT | Caps single-wall channel height expansion along the coolant flow direction (`dh/ds <= tan(max_expand_deg) ≈ 0.123` at 7°) in `size_heights()` (status `dh_ds`; contractions uncapped; `null` disables). 7° is in the classical 2D diffuser range, but Kline/Reneau charts are for symmetric thin-BL diffusers (stall depends on `AR`, `L/W₁`, and inlet blockage), so stall freedom in this curved, single-wall heated channel is verified by Fluent CHT, not by the chart. |

---

## Problems found (not fixed)

1. **Viscosity is extrapolated almost everywhere.** In the current wall temp run, the coolant-side wall is above 480 K at every station. So wall viscosity is the 480 K value throughout, and that value is already extrapolated beyond the correlation's 355 K limit.
2. **The coolant hits IPA's critical temperature** (508 K) at the injector end. For the first 60 mm every property is frozen at its 480 K value. That's why `h_l` is flat there.
3. **The coolant is above IPA's critical pressure.** Near-critical behaviour isn't modelled.
4. **Kerosene constants are used for IPA** in Sieder-Tate.
5. **CEA sees fuel at 293 K**, but in reality it arrives ~500 K from the jacket. Small effect, conservative.
6. **The c* efficiency shrinks the throat but doesn't cool the gas.** Conservative.
7. **`b` is measured at the channel floor**, overstating coolant heating by ~4%.
8. **The recovery temperature goes above the stagnation temperature downstream of the throat.** (Numbers below are from the Oct 11 inputs and the old cone; not rechecked.) T0 is 3339 K, but T_r reaches 3518 K at the exit. The book says this can't happen (p.196). Cause: the ideal-gas T_r formula is fed shifting-equilibrium T, M and γ from CEA. About +6 K at the throat and about +13% driving ΔT at the exit. Options: `T_r = T + r(T0 − T)`, a frozen CEA expansion, or accept it as conservative.

9. **Fin area conventions differ (fins on).** Blong references the flux to `A_wg = dx (w_c + w_fin)` (pitch at the land's mid-height). The coolant heating uses `b` at the channel floor (Book Eq 6.39). About 2% apart at the throat. Blong's own temperature rise (Eq. 29) uses `q dx (w_c + 2 h_c η)`, which isn't the same area as his Eq. 21. The code keeps the book's energy balance (heat in from the gas = heat into the coolant).
10. **Low-Re stations** (Re < 10⁴, near the coolant inlet). Was: Gnielinski extrapolated there. Fixed Nov 24 with the VDI transition and laminar range (section 7). Remaining: G1 is for round tubes; laminar Nu in rectangular channels heated on one side differs (Shah & London; VDI G2). Rough walls likely trip turbulence below Re 2300, which no correlation here captures.

## What you need to decide or cite

- Contraction ratio
- Which paper L* came from
- Why pa = 18 psi
- Sources for the c* efficiency (0.875) and Cf efficiency (0.97)
- Contour: 30° inlet, arc radii 1.65 Rt and 0.382 Rt, sharp cylinder→cone corner. The 80% bell's θn/θe table still needs checking against Rao (1958).
- Wall material: conductivity and allowable temperature, from a datasheet
- Manufacturing limits: wall thickness, channel width, minimum land, height range, roughness
- Sieder-Tate constants for IPA
- An IPA property source that's valid up to ~500 K
- Counterflow and coolant inlet temperature
