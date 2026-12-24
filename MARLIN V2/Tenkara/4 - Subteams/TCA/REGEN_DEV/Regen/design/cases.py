"""
Saved design cases: cases/<name>/ holds one frozen design.

    case.yaml               the full inputs (regen.yaml layout, regen.yaml's comments kept),
                            with a header saying when / what changed vs regen.yaml
    meta.yaml               mode, note, time, git, changed keys, design check
    result.npz              the curves (for comparing without re-running)
    design_check.txt        the design check as printed
    plot.png                the plot
    channel_geometry.csv    the channels, same format as output/
    gas_bc_fluent.csv,      the other hand-off files, same formats as output/
    gas_bc_bartz.csv,
    nx_dxf/contour.dxf, nx_dxf/channel_section.dxf
    regen_sector[_half].dsco  only after "Build CHT sector" (scripts/build_regen_sector.py)

regen.yaml stays the design of record; promote() copies a case's inputs into it.
Git keeps the first six; the CAD, DXFs and Fluent profiles stay local (.gitignore).
"""
import contextlib
import datetime
import hashlib
import io
import re
import shutil

import numpy as np
import yaml

from design.run import SERIES_KEYS, SERIES_KEYS_2D, series, write_files
from util import config as c
from util import provenance as prov
from util import report as rep

CASES_DIR = c.ROOT / "cases"
BASELINE = c.ROOT / "regen.yaml"
HEADER_END = "# ---- end of case header; everything below is regen.yaml layout ----"
_NAME_OK = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.\-]{0,60}$")   # no spaces: Fluent TUI / ANSYS paths


# ------------------------------------------------------------------ yaml text
def _scalar(v):
    t = yaml.safe_dump(v, default_flow_style=True, width=10_000).strip()
    if t.endswith("..."):
        t = t[:-3].strip()
    return t


def _split_comment(rest):
    """'1.3     # note' -> ('1.3     ', '# note'). A '#' inside quotes doesn't count."""
    q = None
    for i, ch in enumerate(rest):
        if q:
            q = None if ch == q else q
        elif ch in "'\"":
            q = ch
        elif ch == "#" and (i == 0 or rest[i - 1].isspace()):
            return rest[:i], rest[i:]
    return rest, ""


def yaml_text(cfg, base_text):
    """cfg written in base_text's layout, so regen.yaml's comments and alignment survive.
    Only values that differ are rewritten. Falls back to a plain dump if the result
    wouldn't read back as exactly cfg."""
    out, section = [], None
    for ln in base_text.splitlines(keepends=True):
        body = ln.rstrip("\r\n")
        eol = ln[len(body):]
        m = re.match(r"^([A-Za-z_]\w*):\s*(#.*)?$", body)
        if m:
            section = m.group(1)
            out.append(ln)
            continue
        m = re.match(r"^(\s+)([A-Za-z_]\w*):(\s*)(.*)$", body)
        sec = cfg.get(section) if section else None
        if m and isinstance(sec, dict) and m.group(2) in sec:
            indent, key, sp, rest = m.groups()
            val, comment = _split_comment(rest)
            old = yaml.safe_load(val) if val.strip() else None
            new = sec[key]
            if old != new or type(old) is not type(new) and not (
                    isinstance(old, (int, float)) and isinstance(new, (int, float))
                    and not isinstance(old, bool) and not isinstance(new, bool)):
                t = _scalar(new)
                val = t.ljust(len(val)) if len(t) < len(val) else (t + ("  " if comment else ""))
                body = f"{indent}{key}:{sp}{val}{comment}".rstrip()
            out.append(body + eol)
        else:
            out.append(ln)
    text = "".join(out)
    if yaml.safe_load(text) != cfg:
        text = yaml.safe_dump(cfg, sort_keys=False)
    return text


def changed(cfg, ref):
    """[(section.key, ref value, cfg value)] for every value that differs."""
    rows = []
    for sec in dict.fromkeys(list(ref) + list(cfg)):
        a, b = ref.get(sec, {}), cfg.get(sec, {})
        if not isinstance(a, dict) or not isinstance(b, dict):
            if a != b:
                rows.append((sec, a, b))
            continue
        for k in dict.fromkeys(list(a) + list(b)):
            if a.get(k, "<missing>") != b.get(k, "<missing>"):
                rows.append((f"{sec}.{k}", a.get(k, "<missing>"), b.get(k, "<missing>")))
    return rows


def strip_header(text):
    """case.yaml text without the case header (what promote() writes to regen.yaml)."""
    i = text.find(HEADER_END)
    if i < 0:
        return text
    j = text.find("\n", i)
    return text[j + 1:] if j >= 0 else ""


# ------------------------------------------------------------------ cases
def valid_name(name):
    return bool(_NAME_OK.match(name or ""))


def list_cases():
    """Case names, newest first."""
    if not CASES_DIR.exists():
        return []
    cs = [p for p in CASES_DIR.iterdir() if (p / "case.yaml").exists() and (p / "meta.yaml").exists()]
    cs.sort(key=lambda p: (p / "meta.yaml").stat().st_mtime, reverse=True)
    return [p.name for p in cs]


def case_dir(name):
    return CASES_DIR / name


def save(name, res, note=""):
    """Write cases/<name>/ from a design.run.Result. Overwrites an existing case of that name."""
    if not valid_name(name):
        raise ValueError("Case name: letters, digits, _ . - only (no spaces, max 61), starting with a letter or digit")
    d = case_dir(name)
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    base_cfg, base_text, _ = c.load(BASELINE)
    diffs = changed(res.cfg, base_cfg)
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    head = [f"# Design case '{name}', saved {now} by app.py, mode: {res.mode}",
            "# Changed from regen.yaml at save time:" if diffs else "# Same as regen.yaml at save time."]
    head += [f"#   {k}: {_scalar(a)} -> {_scalar(b)}" for k, a, b in diffs]
    if note:
        head += ["# Note: " + ln for ln in note.splitlines()]
    head.append(HEADER_END)
    nl = "\r\n" if "\r\n" in base_text else "\n"
    text = nl.join(head) + nl + yaml_text(res.cfg, base_text)
    (d / "case.yaml").write_bytes(text.encode("utf-8"))
    sha = hashlib.sha256(text.encode("utf-8")).hexdigest()

    rel = f"cases/{name}"
    prov.begin(f"{rel}/case.yaml", sha, f"{rel}/case.yaml", "app.py")
    with contextlib.redirect_stdout(io.StringIO()):
        write_files(res, d, geometry=True, dxf=True)
        fig = rep.plot_series([series(res, name)], f"{name} - {res.title}")
        rep.save_figure(fig, d / "plot.png")
    rep.plt.close(fig)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rep.print_design_check([(name, res.rows)])
    (d / "design_check.txt").write_text(buf.getvalue().lstrip("\n"), encoding="utf-8")

    s = series(res, name)
    np.savez_compressed(d / "result.npz", **{k: np.asarray(s[k]) for k in
                                             ("x", "r", "w", "h", "land", "T_r") + SERIES_KEYS
                                             + tuple(k for k in SERIES_KEYS_2D if k in s)},
                        **({"status": np.asarray(s["status"], dtype=str)} if s["status"] is not None else {}))
    meta = dict(name=name, mode=res.mode, saved=now, git=prov.stamp()["git"], note=note,
                changed_from_regen_yaml=[[k, a, b] for k, a, b in diffs],
                x_t=s["x_t"], T_limit=s["T_limit"], limit_name=s["limit_name"],
                T_wl_limit=s["T_wl_limit"], p_crit_Pa=s["p_crit_Pa"], title=s["title"],
                N=int(res.N), design_check=res.rows)
    (d / "meta.yaml").write_text(yaml.safe_dump(meta, sort_keys=False), encoding="utf-8")
    return d


def load(name):
    """(cfg dict, meta dict) of a saved case."""
    d = case_dir(name)
    cfg = yaml.safe_load(strip_header((d / "case.yaml").read_text(encoding="utf-8")))
    meta = yaml.safe_load((d / "meta.yaml").read_text(encoding="utf-8"))
    return cfg, meta


def load_series(name):
    """The saved curves of a case, in the design.run.series() layout (for plots)."""
    d = case_dir(name)
    _, meta = load(name)
    z = np.load(d / "result.npz", allow_pickle=False)
    s = {k: z[k] for k in z.files}
    s.setdefault("status", None)
    s.update(label=name, x_t=meta["x_t"], T_limit=meta["T_limit"], limit_name=meta["limit_name"],
             T_wl_limit=meta["T_wl_limit"], p_crit_Pa=meta["p_crit_Pa"], title=meta["title"])
    return s


def delete(name):
    """Remove cases/<name>/ and everything in it (CAD included). Permanent: files don't go
    to the Recycle Bin. A case.yaml / meta.yaml that was committed is still in git history."""
    if name not in list_cases():           # only an existing folder directly in cases/ (older
        raise FileNotFoundError(f"no case '{name}'")   # names with spaces included)
    shutil.rmtree(case_dir(name))


def promote(name):
    """Make the case the design of record: its inputs (header stripped) become regen.yaml."""
    text = strip_header(case_dir(name).joinpath("case.yaml").read_bytes().decode("utf-8"))
    yaml.safe_load(text)                      # refuse to write something that doesn't parse
    BASELINE.write_bytes(text.encode("utf-8"))


def cad_command(name, half=True):
    """Command line that builds the CHT sector for a case (scripts/build_regen_sector.py,
    in the separate CAD venv). Needs the Purdue VPN and ANSYS Discovery."""
    d = case_dir(name)
    sfx = "_half" if half else ""
    py = c.ROOT / ".venv-cad" / "Scripts" / "python.exe"
    cmd = [str(py), str(c.ROOT / "scripts" / "build_regen_sector.py"),
           "--csv", str(d / "channel_geometry.csv"), "--yaml", str(d / "case.yaml"),
           "--dsco", str(d / f"regen_sector{sfx}.dsco"),
           "--step", str(d / "_cad" / f"regen_sector{sfx}.step"),
           "--manifest", str(d / "_cad" / f"regen_face_tags{sfx}.json")]
    if half:
        cmd.append("--half")
    (d / "_cad").mkdir(exist_ok=True)
    return cmd
