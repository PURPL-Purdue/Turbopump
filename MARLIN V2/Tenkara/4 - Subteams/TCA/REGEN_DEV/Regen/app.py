"""
Regen design app: change any input, see the result, save the designs you want
to keep as cases, compare cases. Nothing is written until you press Save case.

Run (from this folder):   streamlit run app.py

regen.yaml stays the design of record. The page starts from it, saved cases
live in cases/<name>/ (design/cases.py), and "Make this regen.yaml" on the
Cases tab copies a case into it (add the TRACEABILITY rows when you do).
Every run goes through design/run.py, the same code the scripts in scripts/ use.
"""
import contextlib
import copy
import io
import re
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st
import yaml

import coolant
import materials
from design import cases
from design.run import MODES, solve, series
from heat_transfer import coolant_side
from util import config as c
from util import report as rep

st.set_page_config(page_title="Regen design", layout="wide")

CHOICES = {("jacket", "coolant"): list(coolant.FLUIDS),
           ("jacket", "coolant_htc"): list(coolant_side.CORRELATIONS),
           ("jacket", "wall_material"): list(materials.MATERIALS)}
OPEN = {"jacket", "channel_solver"}            # sections expanded by default
GEOM = ("wall_temp_solver", "geometry_file")   # a dropdown of the channel files that exist


def geometry_options(current):
    """None (constant channel), every saved case's channel_geometry.csv, output/'s,
    and whatever path is set now if it's none of those."""
    opts = [None] + [f"cases/{n}/channel_geometry.csv" for n in cases.list_cases()
                     if (cases.case_dir(n) / "channel_geometry.csv").exists()]
    if (c.ROOT / "output" / "channel_geometry.csv").exists():
        opts.append("output/channel_geometry.csv")
    if current not in opts:
        opts.append(current)
    return opts


def geometry_label(v):
    return "none: constant N / w / h below" if v is None else v


def geometry_stamp(cfg, mode):
    """The geometry file's time and size, so an overwritten file isn't served from the cache."""
    f = cfg["wall_temp_solver"].get("geometry_file")
    if mode != "wall" or not f:
        return None
    p = c.ROOT / f
    return (p.stat().st_mtime_ns, p.stat().st_size) if p.exists() else "missing"


# ------------------------------------------------------------------ baseline
def baseline():
    cfg, text, _ = c.load(cases.BASELINE)
    return cfg, text


def comments(text):
    """{(section, key): comment} from regen.yaml, used as input tooltips."""
    out, sec = {}, None
    for ln in text.splitlines():
        m = re.match(r"^([A-Za-z_]\w*):", ln)
        if m:
            sec = m.group(1)
            continue
        m = re.match(r"^\s+([A-Za-z_]\w*):(.*)$", ln)
        if m and sec:
            _, com = cases._split_comment(m.group(2))
            out[(sec, m.group(1))] = com.lstrip("# ").strip()
    return out


def wkey(sec, key):
    return f"in:{sec}.{key}"


def put_into_widgets(cfg, mode=None):
    """Set every input widget from a config dict (start of session, Load, Reset)."""
    for sec, d in cfg.items():
        if not isinstance(d, dict):
            continue
        for k, v in d.items():
            raw = isinstance(v, bool) or (sec, k) in CHOICES or (sec, k) == GEOM
            st.session_state[wkey(sec, k)] = v if raw else cases._scalar(v)
    if mode:
        st.session_state["mode"] = mode


BASE, BASE_TEXT = baseline()
HELP = comments(BASE_TEXT)
if "started" not in st.session_state:
    put_into_widgets(BASE, "channel")
    st.session_state["started"] = True
    st.session_state["loaded_from"] = "regen.yaml"

gone = st.session_state.pop("deleted_case", None)           # Delete case asks for it, then rerun
if gone:
    for k in ("start_from", "case_view"):
        if st.session_state.get(k) == gone:
            del st.session_state[k]
    if gone in st.session_state.get("compare_pick", []):
        st.session_state["compare_pick"] = [n for n in st.session_state["compare_pick"] if n != gone]
    st.session_state["flash"] = f"Deleted case '{gone}'."

pending = st.session_state.pop("pending_load", None)        # Load / Reset ask for it, then rerun
if pending:
    put_into_widgets(*pending[:2])
    st.session_state["loaded_from"] = pending[2]


@st.cache_resource(max_entries=24, show_spinner=False)
def cached_solve(cfg_text, mode, geom_stamp=None):
    """Same inputs -> same result, without re-running (2 s -> instant).
    geom_stamp is only part of the cache key (see geometry_stamp)."""
    return solve(yaml.safe_load(cfg_text), mode)


def solver_notes(res):
    """The scripts' printed summary and validity warnings, as text."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rep.print_summary(res.x, res.dims, res.out, res.jk, res.T_limit, res.limit_name)
        if res.status is not None:
            for st_, msg in (("h_min", "at h_min: target not reachable there, T_wg runs hot"),
                             ("best", "at the coolest height (peak of h_l*phi): target not reachable"),
                             ("dh_ds", "limited by diffuser slope (max_expand_deg)"),
                             ("h_max", "at h_max: cooler than the target even at max height")):
                n = int(np.sum(res.status == st_))
                if n:
                    print(f"  {n} stations {msg}")
        rep.print_checks(res.out, res.jk, res.ei)
    return buf.getvalue()


def check_table(columns):
    """DataFrame of the design check, one column per run."""
    names = list(dict.fromkeys(r["name"] for _, rows in columns for r in rows))
    by = [{r["name"]: r for r in rows} for _, rows in columns]
    data = []
    for nm in names:
        rs = [b.get(nm) for b in by]
        lims = list(dict.fromkeys(rep.limit_text(r) for r in rs if r is not None))
        row = {"check": nm, "limit": " / ".join(lims)}
        for (lab, _), r in zip(columns, rs):
            v, m = rep.check_text(r)
            ok = rep.check_ok(r)
            row[lab] = v + (f"  ({m})" if m else "") + ("" if ok is None else ("  ok" if ok else "  FAIL"))
        last = next((r for r in reversed(rs) if r is not None), None)
        row["where"] = last["where"] if last else ""
        data.append(row)
    return pd.DataFrame(data).set_index("check")


def style_checks(df):
    def colour(v):
        if isinstance(v, str) and v.endswith("FAIL"):
            return "color: #d62728; font-weight: 600"
        if isinstance(v, str) and v.endswith("ok"):
            return "color: #2ca02c"
        return ""
    return df.style.map(colour)


def show_plot(runs, title):
    fig = rep.plot_series(runs, title)
    st.pyplot(fig, clear_figure=True)
    plt.close(fig)


def station_frame(res):
    s = series(res, "")
    df = pd.DataFrame({"x mm": s["x"] * 1e3, "r mm": s["r"] * 1e3, "w mm": s["w"] * 1e3,
                       "h mm": s["h"] * 1e3, "land mm": s["land"] * 1e3, "T_r K": s["T_r"],
                       "T_wg K": s["T_wg"], "T_wl K": s["T_wl"], "T_l K": s["T_l"],
                       "q MW/m2": s["q"] / 1e6, "h_g kW/m2K": s["h_g"] / 1e3,
                       "h_l kW/m2K": s["h_l"] / 1e3, "phi": s["phi"], "v_l m/s": s["v_l"],
                       "p_l psi": s["p_l"] * rep.PA_TO_PSI, "Re": s["Re_l"]})
    if "T_wg_rib" in s:                          # 2D conduction: T_wg above is the hottest point
        at = df.columns.get_loc("T_wg K") + 1
        df.insert(at, "T_wg channel K", s["T_wg_ch"])
        df.insert(at + 1, "T_wg land K", s["T_wg_rib"])
    if s["status"] is not None:
        df["sizing"] = s["status"]
    return df.round(3)


# ------------------------------------------------------------------ sidebar: inputs
with st.sidebar:
    st.header("Inputs")
    names = cases.list_cases()
    src = st.selectbox("Start from", ["regen.yaml"] + names, key="start_from",
                       help="Load the baseline or a saved case into the inputs below")
    b1, b2 = st.columns(2)
    if b1.button("Load", width="stretch"):
        if src == "regen.yaml":
            st.session_state["pending_load"] = (BASE, None, "regen.yaml")
        else:
            cfg_c, meta_c = cases.load(src)
            diff = cases.changed(cfg_c, BASE)
            missing = [k for k, _, b in diff if b == "<missing>"]
            extra = [k for k, a, _ in diff if a == "<missing>"]
            merged = copy.deepcopy(BASE)                # keys regen.yaml has, values from the case
            for sec, dd in merged.items():
                if isinstance(dd, dict) and isinstance(cfg_c.get(sec), dict):
                    dd.update({k: v for k, v in cfg_c[sec].items() if k in dd})
            st.session_state["pending_load"] = (merged, meta_c["mode"], src)
            warn = []
            if missing:
                warn.append(f"no value for {', '.join(missing)} (newer regen.yaml keys): kept regen.yaml's")
            if extra:
                warn.append(f"{', '.join(extra)} no longer in regen.yaml: ignored")
            if warn:
                st.session_state["load_warning"] = f"Case '{src}': " + "; ".join(warn) + "."
        st.rerun()
    if b2.button("Reset to regen.yaml", width="stretch"):
        st.session_state["pending_load"] = (BASE, None, "regen.yaml")
        st.rerun()
    st.caption(f"Loaded: **{st.session_state['loaded_from']}**")
    if "load_warning" in st.session_state:
        st.warning(st.session_state.pop("load_warning"))

    st.radio("Solver", list(MODES), format_func=MODES.get, key="mode")

    cfg, bad = copy.deepcopy(BASE), []
    for sec, d in BASE.items():
        if not isinstance(d, dict):
            continue
        with st.expander(sec, expanded=sec in OPEN):
            for k, v0 in d.items():
                key = wkey(sec, k)
                cur = st.session_state.get(key)
                help_ = HELP.get((sec, k)) or None
                if isinstance(v0, bool) or (sec, k) == GEOM:
                    val = cur
                elif (sec, k) in CHOICES:
                    val = cur
                else:
                    try:
                        val = yaml.safe_load(cur) if str(cur).strip() != "" else None
                    except yaml.YAMLError:
                        val = v0
                        bad.append(f"{sec}.{k}")
                changed = val != v0
                label = f":orange[● {k}]" if changed else k
                if isinstance(v0, bool):
                    st.checkbox(label, key=key, help=help_)
                elif (sec, k) in CHOICES:
                    st.selectbox(label, CHOICES[(sec, k)], key=key, help=help_)
                elif (sec, k) == GEOM:
                    st.selectbox(label, geometry_options(cur), format_func=geometry_label,
                                 key=key, help=help_)
                else:
                    unused_k = (sec == "jacket" and k == "k_wall_W_mK"
                                and st.session_state.get(wkey("jacket", "wall_material"), "constant") != "constant")
                    st.text_input(label, key=key, help=help_, disabled=unused_k)
                cfg[sec][k] = val

# ------------------------------------------------------------------ main
mode = st.session_state["mode"]
diffs = cases.changed(cfg, BASE)
st.title("Regen design")
if "flash" in st.session_state:
    st.success(st.session_state.pop("flash"))
if bad:
    st.error("Can't read " + ", ".join(bad) + " (yaml syntax); using regen.yaml's value there.")
if diffs:
    st.markdown("**Changed from regen.yaml:** " + ", ".join(
        f"`{k}` {cases._scalar(a)} → **{cases._scalar(b)}**" for k, a, b in diffs))
else:
    st.markdown("Same as regen.yaml.")

res, err = None, None
try:
    with st.spinner("Solving..."):
        res = cached_solve(yaml.safe_dump(cfg, sort_keys=False), mode, geometry_stamp(cfg, mode))
except Exception as e:                                    # show it, don't crash the page
    err = e

tab_now, tab_cmp, tab_cases = st.tabs(["Current design", "Compare", "Saved cases"])

with tab_now:
    if err is not None:
        st.error(f"{type(err).__name__}: {err}")
    else:
        notes = solver_notes(res)
        with st.form("save", clear_on_submit=False, border=False):
            f1, f2, f3 = st.columns([2, 4, 1], vertical_alignment="bottom")
            name = f1.text_input("Case name", placeholder="e.g. tw0.8_smooth_hg1.0")
            note = f2.text_input("Note (why this case)")
            go = f3.form_submit_button("Save case", type="primary", width="stretch")
        if go:
            if not cases.valid_name(name):
                st.error("Name: letters, digits, _ . - only, no spaces (start with a letter or digit).")
            elif name in cases.list_cases() and st.session_state.get("overwrite_ok") != name:
                st.session_state["overwrite_ok"] = name
                st.warning(f"'{name}' exists. Press Save case again to overwrite it.")
            else:
                d = cases.save(name, res, note)
                st.session_state.pop("overwrite_ok", None)
                st.success(f"Saved to {d.relative_to(c.ROOT).as_posix()}/")
        st.subheader("Design check")
        st.dataframe(style_checks(check_table([("value", res.rows)])), width="stretch")
        with st.expander("Solver notes and warnings", expanded="**" in notes):
            st.code(notes, language=None)
        show_plot([series(res, "current")], res.title)
        with st.expander("Station table"):
            st.dataframe(station_frame(res), width="stretch", height=400)

with tab_cmp:
    names = cases.list_cases()
    pick = st.multiselect("Saved cases", names, max_selections=4, key="compare_pick")
    with_now = st.checkbox("Include the current (unsaved) design", value=True, disabled=res is None)
    runs, cols = [], []
    if with_now and res is not None:
        runs.append(series(res, "current")); cols.append(("current", res.rows))
    for n in pick:
        _, meta = cases.load(n)
        runs.append(cases.load_series(n)); cols.append((n, meta["design_check"]))
    if len(runs) >= 1:
        st.caption("Line style = run: " + ", ".join(
            f"{s['label']} ({['solid', 'dashed', 'dotted', 'dash-dot', 'dash-dot-dot'][i]})" for i, s in enumerate(runs)))
        st.dataframe(style_checks(check_table(cols)), width="stretch")
        if len(pick) >= 1:
            with st.expander("Inputs that differ between these"):
                cfgs = ([("current", cfg)] if with_now else []) + [(n, cases.load(n)[0]) for n in pick]
                keys = list(dict.fromkeys(k for i in range(1, len(cfgs))
                                          for k, _, _ in cases.changed(cfgs[i][1], cfgs[0][1])))
                if keys:
                    def get(cf, k):
                        s_, kk = k.split(".", 1)
                        return cases._scalar(cf.get(s_, {}).get(kk, "<missing>"))
                    st.dataframe(pd.DataFrame({lab: [get(cf, k) for k in keys] for lab, cf in cfgs},
                                              index=keys), width="stretch")
                else:
                    st.write("Same inputs.")
        show_plot(runs, "Compare: " + " vs ".join(s["label"] for s in runs))
    else:
        st.info("Pick saved cases (and/or keep the current design) to compare.")

with tab_cases:
    names = cases.list_cases()
    if not names:
        st.info("No saved cases yet. Use Save case on the Current design tab.")
    else:
        sel = st.selectbox("Case", names, key="case_view")
        d = cases.case_dir(sel)
        cfg_s, meta = cases.load(sel)
        st.markdown(f"**{sel}**: {MODES[meta['mode']]}, saved {meta['saved']} (git {meta['git']})")
        if meta.get("note"):
            st.markdown(f"> {meta['note']}")
        ch = meta.get("changed_from_regen_yaml") or []
        st.markdown("Changed from regen.yaml when saved: " + (", ".join(
            f"`{k}` {cases._scalar(a)} → {cases._scalar(b)}" for k, a, b in ch) if ch else "nothing"))
        now = cases.changed(cfg_s, BASE)
        if now != [tuple(x) for x in ch]:
            st.caption("regen.yaml has changed since. Differences now: " + (", ".join(
                f"`{k}`" for k, _, _ in now) if now else "none"))
        st.dataframe(style_checks(check_table([(sel, meta["design_check"])])), width="stretch")
        st.markdown("Files: " + ", ".join(f"`{p.relative_to(d).as_posix()}`" for p in sorted(d.rglob("*"))
                                         if p.is_file() and "_cad" not in p.parts))
        if (d / "plot.png").exists():
            st.image(str(d / "plot.png"))
        else:
            st.info("No plot.png in this case folder. Load the case and save it again to make one.")

        st.subheader("Make this regen.yaml")
        st.write("Copies this case's inputs into regen.yaml (the design of record). "
                 "regen.yaml's comments are kept; add TRACEABILITY rows for the changed values. "
                 "The scripts and output/ use regen.yaml from then on.")
        sure = st.checkbox(f"Overwrite regen.yaml with '{sel}'", key=f"sure_{sel}")
        if st.button("Make this regen.yaml", disabled=not sure):
            cases.promote(sel)
            st.session_state["pending_load"] = (cfg_s, meta["mode"], f"regen.yaml (from {sel})")
            st.rerun()

        st.subheader("Build CHT sector")
        st.write("Runs scripts/build_regen_sector.py on this case's channel_geometry.csv "
                 "(CAD venv, Purdue VPN and ANSYS Discovery needed; takes minutes). "
                 "The .dsco goes into the case folder.")
        half = st.checkbox("Half-channel sector (--half)", value=True, key=f"half_{sel}")
        if st.button("Build CHT sector"):
            cmd = cases.cad_command(sel, half=half)
            if not (c.ROOT / ".venv-cad" / "Scripts" / "python.exe").exists():
                st.error("No .venv-cad found (see README, 3D CHT sector CAD).")
            else:
                with st.spinner("Building the sector (minutes)..."):
                    p = subprocess.run(cmd, cwd=c.ROOT, capture_output=True, text=True)
                log = (p.stdout + "\n" + p.stderr).strip()
                (d / "_cad" / "build.log").write_text(log, encoding="utf-8")
                (st.success if p.returncode == 0 else st.error)(
                    f"Exit code {p.returncode}. Log: {(d / '_cad' / 'build.log').relative_to(c.ROOT).as_posix()}")
                st.code("\n".join(log.splitlines()[-30:]), language=None)

        st.subheader("Delete case")
        st.write("Deletes the whole case folder, CAD included. Permanent (not the Recycle Bin); "
                 "a committed case.yaml / meta.yaml is still in git history.")
        sure_del = st.checkbox(f"Delete '{sel}' and all its files", key=f"del_{sel}")
        if st.button("Delete case", disabled=not sure_del):
            cases.delete(sel)
            st.session_state["deleted_case"] = sel        # widgets are reset at the top of the next run
            st.rerun()
