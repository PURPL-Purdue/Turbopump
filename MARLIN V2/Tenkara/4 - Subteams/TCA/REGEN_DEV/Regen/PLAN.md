# Regen solver plan

Goal: a 1D regen sizing tool for a **printed chamber (Cu or Al)** that's good enough to hand
geometry to CAD and set up CHT CFD and FEA. 1D is for rough sizing; CFD and FEA have the final say.

Owner: Parthiv (regen solver). TCA lead: Louis DeSano.
Where it lives: branch `regen_dev` of PURPL-Purdue/Turbopump, folder `MARLIN V2/Tenkara/4 - Subteams/TCA/REGEN_DEV/Regen/`.
Merges: every pull request into `regen_dev` needs approval from Parthiv or Louis (not the one who opened it).
Rule: every new number or correlation gets a row in [TRACEABILITY.md](TRACEABILITY.md) with a source.

## Current State (2026-12-03, commit `ab885a6`)

**Status:** 1D solver + CAD/CHT export pipeline is ~85–90% done; overall hardware readiness is ~60–65% (remaining work is CHT calibration, vendor/material inputs, manifolds, and FEA—not more 1D code).

**Locked decisions:**
- **Manufacturing & material:** Metal LPBF (GRCop-42 baseline, `k = 284 W/m·K` from Blong 2024; bare AlSi10Mg ruled out). Straight axial channels (no spiral unless CHT proves it's needed).
- **Engine point:** `O/F = 1.0` (matches turbopump BEP sizing, `1.9 kg/s` per propellant, `Pc = 440 psi`, `pa = 18 psi`, `CR = 6`, `L* = 1.3 m`, `R_conv = 1.5 Rt`, 80% Rao bell).
- **Channels:** Constant `w = 1.5 mm`, `h = 1.5–4.0 mm`, `max_expand_deg = 7.0°` (`dh/ds` cap), `t_w = 1.0 mm`, `t_jacket = 4.0 mm`, `land_min = 0.8 mm`, `eps_rough = 0.08 mm`. (Skip variable width—hurts diffuser AR, LPBF overhang, and `(w/t_w)²` stress for negligible Δp gain.)
- **Thermal rules:** Keep gas `T_0` at ideal CEA (no `c*` discount) and use explicit `hg_margin` (`1.0` nominal, `1.3` margin check). Stay supercritical (`p_out > 691 psi`, ideally `> 725 psi`) to eliminate CHF and keep single-phase CHT valid. Target `T_wl ≤ 750 K` (IPA coking ceiling) and `T_wg ≤ 850 K` bare-wall (treat future film cooling as bonus margin unless `1.3×` CHT requires it).
- **Fluent CHT frame & inputs:** XZ plane `(x, 0, r)` in metres (`+Z` radial outward, matching `scripts/build_regen_sector.py`: `output/gas_bc_fluent.csv` + live Bartz `output/gas_bc_bartz.csv`) and 50-pt `5.50 MPa` IPA table (`coolant/data/ipa_fluent_5p5MPa.csv`, `270–1100 K`).

**Active step right now:**
- Re-run `channel_solver.py` → `build_regen_sector.py` → **Fluent CHT** on the new `h_max = 4.0 mm`, `7°` `dh/ds` sector (using native `gas_bc_bartz.csv`) to confirm the separation bubble is gone, compare CHT `T_wg`, `T_wl`, `h_l`, `φ`, and `Δp` (smooth & `k_s = 0.08 mm`) against 1D, and check survival at `hg_margin = 1.3`.

**Open handoffs / decisions waiting on others:**
- **Print vendor:** confirm min `t_w`, `land_min`, `w`, `h_min`, max build height, and cold-flow a coupon for real `k_s` / powder constriction.
- **GRCop-42 datasheet / witness coupons:** lock `k(T)`, `YS(T)`, `E(T)`, and LCF limit for Ansys Mechanical FEA.
- **Injector team:** hand off warm fuel exit state (`T_l_out ≈ 385–410 K`, ~12% lower IPA density than 293 K) for orifice sizing and seal ratings.
- **Mechanical:** size inlet/outlet manifolds (`q_manifold ≪ Δp_channel`, depowdering access) and run FEA on the CHT temperature field.

## Map

```mermaid
mindmap
  root((Regen solver))
    0 Housekeeping
      Team repo - protected regen branch
      TRACEABILITY current
      One config file
      Shared benchmark case
    1 Coolant
      Ethanol via CoolProp stand-in
      IPA research task - teammate
        Properties to 800 K
        Pseudo-critical behavior
        Boiling / CHF / coking
        Failure modes
    2 Materials and manufacturing
      Cu alloy datasheet
      Al alloy datasheet
      Printed roughness
      Min wall / land / height
    3 Heat transfer physics
      Correlation switch
        Sieder-Tate
        Dittus-Boelter
        Gnielinski
      Rough-wall friction
      Fin conduction on lands
      Fix low-Re chamber stations
    4 Checks
      Stress flags
      Validation vs Blong 2024
      Cross-check team codes
    5 Hardware outputs
      Manifold sizing
      Manifold profile to NX
      CAD refresh
      FEA refresh
    6 CHT CFD
      One-channel sector
      Compare 1D vs CFD
      Pick correlation
    7 Film cooling - after base is validated
      Needed or not
      Model with a source
      Fuel split and Isp cost
      Validate
    Later
      Simple GUI
```

## Checklist

Status: `[ ]` todo · `[~]` in progress · `[x]` done. Each item has a done-when.

### 0. Housekeeping
- [x] **Local git cleaned up and committed** on `main` (old code kept on `archive/full-2026-10-01`). `requirements.txt` pins versions; every output records what made it.
- [x] **`regen_dev` branch in the team repo.** Branch `regen_dev` off Turbopump's `main` (a snapshot: other teams' folders stay frozen on it, which is fine; they keep working on `main`). The solver is in `MARLIN V2/Tenkara/4 - Subteams/TCA/REGEN_DEV/Regen/` on that branch.
  *Done when:* the solver runs from a fresh clone of `regen_dev`.
- [x] **Protect `regen_dev`.** CODEOWNERS on the `regen_dev` branch only, listing Parthiv and Louis for `REGEN_DEV/` (GitHub reads CODEOWNERS from the branch a PR merges into, so `main` is unaffected). Turned on for `regen_dev` only: require a pull request, 1 approval, review from Code Owners, no force-push, no deletion.
  *Done when:* a pull request into `regen_dev` can't merge without Parthiv's or Louis's approval, and nothing changed for other teams.
- [x] **Contributing section** in the README: the TRACEABILITY rule, how to run, and that changes go through pull requests into `regen_dev`.
- [x] **TRACEABILITY.md current** with the regen.yaml inputs (kept current through 2026-12-03, commit `ab885a6`). Keep it current on every input change.
- [x] **Wall temp solver takes real geometry:** `geometry_file` in regen.yaml reads N, w(x), h(x) (e.g. `output/channel_geometry.csv` from the channel solver). The constant 36 × 2×1 mm values are only the fallback.
- [x] **Physics separated from run scripts:** physics in `engine/`, `heat_transfer/`, `jacket/`, `coolant/`; scripts in `scripts/`; printing and files in `util/`. Results identical to before the split.
- [x] **One config file** for all inputs (engine + jacket + channel).
### 1. Coolant
- [ ] **Ethanol module via CoolProp** (optional / deprioritized now that `ipa_gemini` + `ipa_fluent_5p5MPa.csv` cover supercritical IPA).
- [x] **IPA research brief** completed (`../reports/Isopropyl Alcohol Regenerative Cooling Dataset 2.pdf`):
  - Supercritical properties 270–850 K at 5.00–6.00 MPa (VT-PR-MC + DIPPR-107, Chung 1988 dense-fluid `μ`, Polar-Calibrated Stiel–Thodos 1964 `k`), 1 K grid across `T_pc` (`500–530 K`), per-property extrapolation flags.
  - Pseudo-critical behavior (`T_pc ≈ 517 K` at 5.5 MPa), subcritical boiling/CHF avoided by staying `p > 691 psi`, copper-catalyzed coking ceiling `T_wl ≤ 750 K`.
- [x] **Review IPA research:** audited against primary data (Pang 2007, Kerscher 2024, Yang et al. 2026, Scalabrin & Stringari 2009); known bulk-liquid errors and `> 600 K` no-EOS-data limit documented in `TRACEABILITY.md` §6a and flagged in `util/report.py`.
- [x] **Slot IPA table into the code:** `coolant/ipa_gemini.py` + reproducible generator `coolant/data/make_ipa_gemini.py` (`--check`) + 50-pt Fluent CHT table `coolant/data/ipa_fluent_5p5MPa.csv` (`270–1100 K`, `make_ipa_fluent.py`). Upgraded cold-liquid `μ` (`≤ 390 K`) to DIPPR Eq. 101 + Lucas (1981) smoothly blended (`390–430 K`) into Chung (1988) dense-fluid `μ`, eliminating the `−16%` cold-liquid bias at `293 K`.
- [x] **Max heat flux vs. CHF clarified:** at supercritical pressure (`p > 691 psi`) there is no classical boiling CHF cliff; practical limits are wall temperature (`T_wg ≤ 850 K` GRCop-42), coking (`T_wl ≤ 750 K`), and supercritical HTD if `T_wl >> T_pc` at low `P/Pc`.
- [ ] Find IPA coefficients for sieder-tate (low priority: using `gnielinski` and `krasnoshchekov` instead)
- [ ] How similar is ethanol to ipa in terms of cooling?
- [x] See if the chem casts website is of any use *(checked: `chem-casts.com` is a browser front-end over open-source `thermo`/DIPPR/cubic EOS — adds nothing beyond `ipa_props` / `ipa_gemini`)*

### 2. Materials and manufacturing (decisions, need sources)
- [~] Cu alloy (L-PBF GRCop-42): baseline `k = 284 W/m·K` (Blong 2024) and `T_wg ≤ 850 K` in solver; still need vendor datasheet / witness-coupon `k(T)`, `YS(T)`, `E(T)`, `α` for FEA.
- [x] Al alloy: evaluated in Dataset 2 Part 6 — bare LPBF AlSi10Mg ruled out above ~12 MW/m² without TBC + heavy film cooling; locked to LPBF GRCop-42.
- [~] Printed surface roughness: `eps_rough = 0.08 mm` (Blong 2024 AM estimate); still need printed-coupon cold-flow to measure actual `k_s` and powder constriction.
- [ ] Printer limits: confirm vendor min wall, min land, channel width/height range, and max build height (`L_total ≈ 321 mm` at `CR = 6`).

### 3. Heat transfer physics
- [x] **Correlation switch:** `sieder_tate`, VDI G1 `gnielinski` (+ laminar/transition), and supercritical `krasnoshchekov` (1967) wired in `heat_transfer/coolant_side.py` with range warnings in `util/report.py` (`Pr/Pr_w`, `Re`, `ρ_w/ρ_b`, `T_wl/T_pc`, `P/Pc`, per-property extrapolation).
- [x] **Rough-wall friction** wired to the printed roughness (`eps_rough_mm` → Colebrook via `fluids`)
- [x] real friction factor calculated using colebrook and haaland
- [x] **Fin conduction on the lands** (fin efficiency, grid-independent `m`)
- [x] **Fix the low-Re chamber stations** (VDI G1 laminar/transition blend; note hot chamber `Re ≈ 18k–39k`, cold exit inlet `Re ≈ 4.5k`)
- [x] **Explicit gas-side margin & anti-stall shaping:** `jacket.hg_margin` (`1.0` nominal / `1.3` margin), `channel_solver.max_expand_deg = 7.0°` (`dh/ds` cap), `h_max = 4.0 mm`, and `R_conv = 1.5 Rt` cylinder→cone shoulder fillet (exact `L*` volume).
- [ ] Model conduction into outer jacket *(low priority for 1D — captured directly in Fluent 3D CHT)*
- [x] **Surface roughness into liquid-side HTC:** opt-in `jacket.rough_gnielinski` toggle added (`false` default; Stimpson 2016 overprediction warning printed when on; calibrate against Fluent CHT).

### 4. Checks
- [ ] **Stress flags in the report:** hoop stress from Δp plus a thermal-strain estimate, vs yield at temperature
- [ ] get data to validate against: Prior NASA, PURPL, PSP data. 
- [ ] **Compare team codes** on the benchmark case

### 5. Hardware outputs
- [x] **Automated 3D CHT sector CAD & NX DXFs:** `scripts/build_regen_sector.py` (full & `--half` watertight `.dsco` with Share Topology + Named Selections), `output/nx_dxf/contour.dxf` (with `R_conv` shoulder fillet + `OUTER_WALL`), and `output/nx_dxf/channel_section.dxf` (YZ cutter + CHT sector wedge).
- [x] **Fluent hot-wall BCs on `(x, 0, r)`:** `output/gas_bc_fluent.csv` (`gas-bc`) and live wall-T-coupled `output/gas_bc_bartz.csv` (`gas-bartz`), both carrying `hg_margin` and matching `regen_sector.dsco` (`+Z` radial).
- [ ] **Manifold sizing:** manifold velocity head small compared with channel Δp; depowdering access; seals rated for `T_l_out ≈ 390–415 K`
- [ ] **Manifold profile export to NX**
- [ ] **CAD refresh** from the final CHT-verified heights
- [ ] **FEA refresh** from the current CAD (Ansys Mechanical with CHT temps + pressure loads)
- [ ] Export HTC's (gas and coolant side) along the entire contour for FEA input

### 6. CHT CFD
- [~] One-channel / half-channel periodic sector (`build_regen_sector.py --half`): initial `h_max = 8 mm` run completed and exposed a diffuser separation bubble; re-running on `h_max = 4.0 mm` + `7°` `dh/ds` with native `gas_bc_bartz.csv` and `ipa_fluent_5p5MPa.csv`.
- [ ] Record mesh y+, turbulence model, property model
- [ ] Compare wall T, h, Δp (smooth & `k_s = 0.08 mm`, `hg_margin = 1.0` & `1.3`) against 1D; pick or calibrate the correlation

### 7. Film cooling
*Start when:* the base regen is validated (sections 3, 4 and 6 done). The film changes the gas-side boundary condition, so an unvalidated base hides what the film is doing. If film cooling turns out to be needed, redo section 5 (CAD, FEA) afterwards.
- [ ] **Needed or not.** Run the validated base at the final inputs.
  *Done when:* a clear yes or no, e.g. whether T_wg can be held at the limit everywhere without stations clamped at h_min, and whether the coolant Δp and outlet temperature are acceptable.
- [ ] Film model with a source: NASA CR-135052 seems very promising.
- [ ] **Fuel split and its cost:** film fraction, whether it's taken after the jacket or before it, the core O/F shift, and the c* / Isp penalty.
- [ ] **Validate** against film-cooled test data (source to find).
- [ ] **Injector hand-off:** film orifice count and size, for the injector design.

### Later
- [ ] Simple GUI (Streamlit) once inputs settle
