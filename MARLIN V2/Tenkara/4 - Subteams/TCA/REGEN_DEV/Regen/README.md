# Regen

Regenerative cooling analysis for the IPA / LOX engine, following Heister et al.,
*Rocket Propulsion*, section 6.5.2. Where every input and equation comes from:
[TRACEABILITY.md](TRACEABILITY.md).

## Quick start

You need [Python 3.13](https://www.python.org/downloads/) (Windows, Linux or an Apple Silicon Mac).

1. Get the code: branch `regen_dev` of
   [PURPL-Purdue/Turbopump](https://github.com/PURPL-Purdue/Turbopump/tree/regen_dev).
   In GitHub Desktop, clone the repo and switch the current branch to `regen_dev`.
2. Open a terminal in this folder (`MARLIN V2/Tenkara/4 - Subteams/TCA/REGEN_DEV/Regen`).
3. Install once: `python -m pip install -r requirements.txt`
4. Start the app: `python -m streamlit run app.py`. It opens in your browser.
   To see the saved designs, open the **Saved cases** tab, or pick one under
   **Start from** and press **Load**.

Everything runs on your own computer. Only the CAD button needs more (Windows, ANSYS Discovery, Purdue VPN).

## Layout

Physics lives in packages that never read the config. The scripts read
`regen.yaml` and pass the values in. Printing and files are in `util/`.

| Path | What's in it |
|---|---|
| `regen.yaml` | Every input: engine, chamber, contour, jacket, models, both solvers' channel settings |
| `app.py` | Design app: edit inputs, see results, save / compare cases (see Design app) |
| `cases/` | Saved design cases, one folder each (inputs, results, plot and channel geometry are in git; CAD, DXFs and Fluent profiles aren't) |
| **Run scripts** | |
| `scripts/channel_solver.py` | Design: give w and a target T_wg, get the channel height h(x). Writes `output/channel_geometry.csv`, `output/gas_bc_fluent.csv`, and optional NX DXFs in `output/nx_dxf/` |
| `scripts/wall_temp_solver.py` | Analysis: give the channels (constant, or a geometry file with h(x)), get wall / coolant temperatures and pressure |
| `scripts/build_regen_sector.py` | 3D CAD: build a 1-channel (or `--half`) CHT sector from `output/channel_geometry.csv` -> `output/regen_sector[_half].dsco` with Named Selections + Share Topology |
| `scripts/discovery_tag_and_share.py` | Headless ANSYS Discovery helper called by `build_regen_sector.py` |
| `scripts/engine_sizing.py` | CEA sizing sanity check |
| `studies/studies.py` | Parameter studies (currently CEA chamber temperature vs O/F) |
| **Physics** | |
| `engine/engine_inputs.py` | Engine definition from `regen.yaml`, converted to SI |
| `engine/cea_interface.py` | Engine sizing (`size_engine`) and hot-gas state along the contour (`gas_side_states`) from CEA |
| `engine/contour.py` | Wall profile, injector face -> exit, with an 80% Rao bell |
| `engine/rao_bell.py` | Team's bell contour script (heatsink engine repo), vendored unmodified; only its Rao angle lookup is used |
| `heat_transfer/gas_side.py` | Recovery temperature, Bartz h_g, hot-gas conditions along the contour |
| `heat_transfer/coolant_side.py` | Coolant-side h_l correlations (`sieder_tate`, `gnielinski`, `krasnoshchekov`), picked by name in `regen.yaml` |
| `heat_transfer/conduction_2d.py` | Optional 2D conduction in the channel cross-section (`jacket.conduction_2d`): hot spots over the lands. Replaces the 1D wall + fins in both solvers |
| `heat_transfer/friction.py` | Channel friction factor (smooth-wall fits, Colebrook when rough) |
| `coolant/` | Coolant property modules (`ipa_props.py`, `ipa_gemini.py`) and generators (`data/make_ipa_gemini.py`, `data/make_ipa_fluent.py`), picked by name in `regen.yaml` |
| `jacket/jacket_inputs.py` | Jacket section of `regen.yaml` -> the `Jacket` the physics takes |
| `jacket/geometry.py` | Channel dimensions, channel-count rule, reading a channel geometry file |
| `jacket/march.py` | The 6.5.2 march: station balance, coolant update, forward march |
| `jacket/sizing.py` | Inverse: channel height for a target T_wg |
| **Support** | |
| `util/config.py` | Loads `regen.yaml` (or the file named in `REGEN_CONFIG`) |
| `util/report.py` | Printed summary, checks, station table, design check, plots |
| `design/run.py` | One solver run from a config dict: `solve(cfg, 'channel' / 'wall')`. The scripts and the app both use it |
| `design/cases.py` | Saved cases: save, load, compare data, make a case the new `regen.yaml`, CAD command |
| `util/export.py` | `contour.dxf`, `channel_geometry.csv`, `gas_bc_fluent.csv` |
| `util/provenance.py` | The stamp on every output: DXF header, CSV comment lines, plot footer, `inputs_used.yaml` |
| `tests/test_conduction_2d.py` | Checks for the 2D option: `python tests/test_conduction_2d.py`, or name the ones to run |
| `output/` | Generated files (gitignored). `inputs_used.yaml` records what made them: time, git commit, yaml hash, and an exact copy of the yaml |
| `../Regen Cad/` | NX parts (outside this repo) |
| `reference/` | Textbook, papers, RPA output, CEA example. Local only, not in git (copyrighted) |

Optimization studies, the Blong 2024 paper models, the old sizing scripts, the throat
solver and the ethanol inputs are on branch `archive/full-2026-10-01`.

## Setup

Python 3.13, ideally in its own virtual environment. From this folder:

```
python -m pip install -r requirements.txt
```

Versions are pinned exactly. CEA and the property packages ship their own data,
so a different version can change the numbers.

## Running

```
python scripts/channel_solver.py      # size h(x); writes output/channel_geometry.csv
python scripts/wall_temp_solver.py    # analyse that channel (run channel_solver.py first)
python scripts/engine_sizing.py       # sizing sanity check
python studies/studies.py
```

Both solvers end with a **design check**: every limit (T_wg, T_wl coking limit,
coolant outlet pressure vs IPA's critical pressure and vs chamber pressure,
minimum land), the value, the margin, and where it happens. The plot is saved to
`output/channel_solver.png` / `output/wall_temp_solver.png` as well as shown.

### Design app

```
python -m streamlit run app.py
```

Opens in the browser. Every input from `regen.yaml` is in the sidebar (hover the
? for the yaml comment); change any of them and the design check, plot and station
table update in a second or two. Changed inputs are marked orange and listed at the
top. Nothing is written until you save.

- **Save case** writes `cases/<name>/`: the full inputs as `case.yaml` (regen.yaml's
  layout and comments, with a header saying what changed), the design check, the
  plot, `channel_geometry.csv`, both Fluent hot-wall profiles and the NX DXFs.
  The files' provenance stamps point at that `case.yaml`.
- **Start from / Load** puts `regen.yaml` or a saved case back into the inputs.
- **Compare** overlays saved cases (and the current unsaved design) on one plot,
  one line style each, with the design check side by side and the inputs that differ.
- **Saved cases** shows a case and has three buttons:
  - *Make this regen.yaml* copies the case's inputs into `regen.yaml`, the design of
    record. Add TRACEABILITY rows for the changed values when you do.
  - *Build CHT sector* runs `scripts/build_regen_sector.py` on the case's geometry
    (CAD venv, Purdue VPN, ANSYS Discovery); the `.dsco` lands in the case folder.
  - *Delete case* (tick the confirm box first) removes the whole case folder, CAD
    included. Permanent: it doesn't go to the Recycle Bin.

Case names: letters, digits, `_ . -`, no spaces.

The wall temp solver reads `wall_temp_solver.geometry_file`. In the app it's a
dropdown of every saved case's `channel_geometry.csv` (plus `output/`'s), so you can
analyse one case's channels with other inputs, e.g. smooth-sized channels with
`rough_gnielinski: true`.

To analyse the channel the solver just sized, or an edited copy of it: set
`wall_temp_solver.geometry_file: output/channel_geometry.csv` (or your copy).
The file must match the current contour; if the engine inputs changed, re-run
the channel solver first.

### 3D CHT sector CAD (`build_regen_sector.py`)

Generates a watertight 1-channel (`output/regen_sector.dsco`) or half-channel (`output/regen_sector_half.dsco`) solid+fluid sector with tangent coolant extensions, Share Topology, and Named Selections (`hot_wall`, `jacket_wall`, `symmetry` / `symmetry_solid` + `symmetry_fluid`, `solid_ends`, `coolant_inlet`, `coolant_outlet`, `extension_walls`), ready to import directly into Fluent Meshing (leave **Apply Share Topology = No**).

One-time setup (separate venv keeps the pinned 1D solver environment untouched):

```powershell
python -m venv .venv-cad
.venv-cad\Scripts\python.exe -m pip install -r requirements-cad.txt
```

Run after `channel_solver.py` (requires Purdue VPN for ANSYS license and discrete NVIDIA GPU enabled for Discovery):

```powershell
.venv-cad\Scripts\python.exe scripts\build_regen_sector.py          # full 1-channel sector
.venv-cad\Scripts\python.exe scripts\build_regen_sector.py --half   # half-channel sector (halves mesh cells; use half mass flow per channel)
```

Intermediates (`.step`, face-tag manifest, Discovery log) are written to `output/_cad_tmp/`.

### Hot-wall boundary condition for Fluent (CHT)

Both solvers write two Fluent CSV point profiles on the gas-side wall at
`(x, 0, r)` in metres (`x` along the engine axis from the injector face,
radius on `+Z`, matching `scripts/build_regen_sector.py` / `regen_sector.dsco`):

- `output/gas_bc_fluent.csv` (profile `gas-bc`): fixed Bartz `h-g` at the
  converged 1D `T_wg`, `t-r`, `q-1d`, and `t-wg-1d`.
- `output/gas_bc_bartz.csv` (profile `gas-bartz`): wall-temperature-independent
  Bartz `h-ref`, `t-inf`, and `t-r`, so Fluent can evaluate live `T_w`-coupled
  Bartz via a Named Expression:
  `h_g(T_w) = h-ref * ((0.5 * (t-inf + T_w)) / T0)^(-(0.8 - 0.2*omega))`
  (`T0` and `0.8 - 0.2*omega` are printed when the profile is written).

1. File > Read > Profile, pick the CSV.
2. Hot-gas wall > Thermal > Convection: heat transfer coefficient `gas-bc h-g`,
   free stream temperature `gas-bc t-r`.
3. Profiles dialog: the default interpolation is the nearest point, so values
   step between stations. Use Inverse Distance or Least Squares, or more
   `contour.stations` for the export run.
4. Walls outside the station range (inlet / outlet extensions): adiabatic, no profile.

`q-1d` and `t-wg-1d` are the 1D results, for comparing against the CHT (with
`conduction_2d` on: the 2D results averaged over the channel pitch). h_g
was evaluated at the 1D T_wg (Bartz depends on T_wg), so after a first CHT run
it can be updated with the CHT T_wg.

For the coolant fluid material in Fluent (NIST REFPROP does not include IPA),
`coolant/data/ipa_fluent_5p5MPa.csv` provides a 50-point piecewise-linear table
(270-1100 K at 5.50 MPa, matching `ipa_gemini` equations; regenerated with
`python coolant/data/make_ipa_fluent.py`). Always export the nominal CHT hot-wall
BC at `hg_margin: 1.0`, and run `hg_margin: 1.3` as a separate sensitivity case.

## Contributing

- Every new or changed input, equation or correlation needs a row in
  [TRACEABILITY.md](TRACEABILITY.md) with its source.
- Work on your own branch and open a pull request into `regen_dev`. Parthiv or Louis has to approve it.
- Run `python tests/test_conduction_2d.py` first. The two CHT comparisons say SKIPPED unless
  you have the Fluent results, which aren't in git.
- Don't commit CAD, papers or `output/`. `.gitignore` already leaves them out.

## Adding a model

- Coolant-side correlation: a function in `heat_transfer/coolant_side.py`, an entry
  in `CORRELATIONS`, a TRACEABILITY row, then `jacket.coolant_htc` in `regen.yaml`.
- Coolant: a module with the `ipa_props` interface in `coolant/`, an entry in
  `FLUIDS`, then `jacket.coolant`.
