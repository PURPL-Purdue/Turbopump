"""htmllog: write a Python program's output to a single self-contained HTML report.

    from htmllog import logger

    logger.configure("run.html", title="My run")
    sec = logger.add_tab("Results").add_section("Summary")
    tbl = sec.add_table(["case", "error"])
    tbl.add_row("A", 0.01)
    sec.add_log("Events").warn("residual is high")
    sec.add_picture(fig, caption="matplotlib or plotly figure")

Threads can log freely. For multiprocessing, call logger.enable_multiprocessing()
in the main process before starting workers; only the main process writes the file.

The report is written on exit, including after an uncaught exception or SIGTERM.
Matplotlib, Plotly (+ kaleido) and Pillow are only needed if you log those objects.

Made with help from Claude
"""

from __future__ import annotations

import atexit
import base64
import datetime as dt
import functools
import html
import io
import json
import logging
import multiprocessing
import os
import signal
import sys
import threading
import time
import traceback
import uuid
from multiprocessing.connection import Client, Listener
from pathlib import Path

__all__ = ["logger", "HTMLLogger", "Tab", "Section", "ListBlock", "Table", "Log"]

_LEVELS = ("debug", "normal", "success", "warn", "error", "critical")
_ALIASES = {"green": "success", "good": "success", "ok": "success",
            "warning": "warn", "info": "normal", "red": "error"}
_ENV = "HTMLLOG_SERVER"
_IMAGE_TYPES = {".png": "png", ".jpg": "jpeg", ".jpeg": "jpeg", ".gif": "gif",
                ".webp": "webp", ".svg": "svg+xml"}


def _esc(value) -> str:
    """HTML-escape anything, without ever raising."""
    try:
        return html.escape(str(value))
    except Exception:
        return html.escape(f"<unprintable {type(value).__name__}>")


def _now() -> str:
    return dt.datetime.now().isoformat(sep=" ", timespec="milliseconds")


def _new_key() -> str:
    return uuid.uuid4().hex


def _rebuild(cls_name, key, title):
    """Recreate a handle that was passed to another process."""
    cls = globals()[cls_name]
    obj = cls.__new__(cls)
    obj._owner, obj.key, obj.title = logger, key, title
    for name in ("items", "rows", "columns", "entries", "blocks"):
        setattr(obj, name, [])
    return obj


class _Node:
    def __reduce__(self):
        return _rebuild, (type(self).__name__, self.key, self.title)


class _Block(_Node):
    def __init__(self, owner: "HTMLLogger", title=None):
        self._owner = owner
        self.title = title
        self.key = _new_key()

    def _heading(self) -> str:
        return f"<h3>{_esc(self.title)}</h3>" if self.title else ""


class Text(_Block):
    def __init__(self, owner, text, mono=False):
        super().__init__(owner)
        self.text, self.mono = str(text), mono

    def render(self):
        tag = "pre" if self.mono else "p"
        return f"<{tag}>{_esc(self.text)}</{tag}>"


class ListBlock(_Block):
    def __init__(self, owner, title=None, items=(), ordered=False):
        super().__init__(owner, title)
        self.items, self.ordered = list(items), ordered

    def add_item(self, item):
        item = str(item)
        if self._owner._remote:
            self._owner._send(("item", self.key, item))
            return self
        with self._owner._lock:
            self.items.append(item)
            self._owner._touch()
        return self

    def render(self):
        tag = "ol" if self.ordered else "ul"
        body = "".join(f"<li>{_esc(i)}</li>" for i in self.items)
        return f"{self._heading()}<{tag}>{body}</{tag}>"


class Table(_Block):
    def __init__(self, owner, columns=None, title=None):
        super().__init__(owner, title)
        self.columns = [str(c) for c in columns] if columns else []
        self.rows: list[list[str]] = []

    def add_row(self, *values, **named):
        """add_row(1, 2), add_row([1, 2]), add_row({"a": 1}) or add_row(a=1)."""
        if len(values) == 1 and isinstance(values[0], (list, tuple, dict)):
            values = values[0]
        if isinstance(values, dict):
            named, values = {**values, **named}, ()
        if self._owner._remote:
            self._owner._send(("row", self.key, [self._fmt(v) for v in values],
                               {str(k): self._fmt(v) for k, v in named.items()}))
            return self
        with self._owner._lock:
            if named:
                named = {str(k): v for k, v in named.items()}
                for key in named:
                    if key not in self.columns:
                        self.columns.append(key)
                        for row in self.rows:
                            row.append("")
                row = [self._fmt(named.get(c, "")) for c in self.columns]
            else:
                if self.columns and len(values) > len(self.columns):
                    raise ValueError(f"row has {len(values)} values, "
                                     f"table has {len(self.columns)} columns")
                row = [self._fmt(v) for v in values]
                row += [""] * (len(self.columns) - len(row))
            self.rows.append(row)
            self._owner._touch()
        return self

    @staticmethod
    def _fmt(value):
        # Snapshot as text now, so later mutation does not change the log.
        try:
            return f"{value:.6g}" if isinstance(value, float) else str(value)
        except Exception:
            return f"<unprintable {type(value).__name__}>"

    def render(self):
        head = "".join(f"<th tabindex='0'>{_esc(c)}</th>" for c in self.columns)
        body = "".join("<tr>" + "".join(f"<td>{_esc(v)}</td>" for v in r) + "</tr>"
                       for r in self.rows)
        thead = f"<thead><tr>{head}</tr></thead>" if head else ""
        return (f"{self._heading()}<div class='scroll'><table>{thead}"
                f"<tbody>{body}</tbody></table></div>")


class Log(_Block):
    def __init__(self, owner, title="Log", collapsed=False):
        super().__init__(owner, title)
        self.collapsed = collapsed
        self.entries: list[tuple[str, str, str, str]] = []

    def add_entry(self, message, level="normal", details=None):
        level = _ALIASES.get(level.lower(), level.lower())
        if level not in _LEVELS:
            raise ValueError(f"unknown level {level!r}; use one of {_LEVELS}")
        entry = (_now(), level, str(message), "" if details is None else str(details))
        if self._owner._remote:
            self._owner._send(("entry", self.key, entry))
            return self
        with self._owner._lock:
            self.entries.append(entry)
            self._owner._touch()
        return self

    def debug(self, msg, details=None): return self.add_entry(msg, "debug", details)
    def info(self, msg, details=None): return self.add_entry(msg, "normal", details)
    def success(self, msg, details=None): return self.add_entry(msg, "success", details)
    def warn(self, msg, details=None): return self.add_entry(msg, "warn", details)
    def error(self, msg, details=None): return self.add_entry(msg, "error", details)
    def critical(self, msg, details=None): return self.add_entry(msg, "critical", details)

    def exception(self, msg, exc=None):
        """Log an error with a traceback. Call inside an `except` block."""
        exc = exc or sys.exc_info()[1]
        tb = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__)) if exc else None
        return self.add_entry(msg, "error", tb)

    def render(self):
        counts = {lv: 0 for lv in _LEVELS}
        rows = []
        for stamp, level, msg, details in self.entries:
            counts[level] += 1
            extra = (f"<details><summary>details</summary><pre>{_esc(details)}</pre></details>"
                     if details else "")
            rows.append(f"<tr data-level='{level}'><td class='time'>{stamp}</td>"
                        f"<td><span class='tag {level}'>{level}</span></td>"
                        f"<td class='msg'>{_esc(msg)}{extra}</td></tr>")
        chips = "".join(f"<button class='chip {lv}' data-filter='{lv}' aria-pressed='true'>"
                        f"{lv} {n}</button>" for lv, n in counts.items() if n)
        state = "" if self.collapsed else " open"
        return (f"<details class='log'{state}><summary>{_esc(self.title)} "
                f"<small>{len(self.entries)} entries</small></summary>"
                f"<div class='tools'>{chips}<input type='search' placeholder='Filter messages' "
                f"aria-label='Filter messages'></div><div class='scroll tall'><table>"
                f"<thead><tr><th>Date</th><th>Level</th><th>Message</th></tr></thead>"
                f"<tbody>{''.join(rows)}</tbody></table></div></details>")


class Picture(_Block):
    def __init__(self, owner, uri, caption=None):
        super().__init__(owner)
        self.uri, self.caption = uri, caption

    def render(self):
        cap = f"<figcaption>{_esc(self.caption)}</figcaption>" if self.caption else ""
        alt = _esc(self.caption or "logged figure")
        return f"<figure><img src='{self.uri}' alt='{alt}'>{cap}</figure>"


def _to_data_uri(obj, kind, dpi, width, height, scale) -> str:
    """Convert a figure, PIL image, path or PNG bytes to a data URI."""
    module = (type(obj).__module__ or "").split(".")[0]
    kind = kind.lower() if kind else None
    if isinstance(obj, tuple):          # (fig, ax)
        obj = obj[0]
        module = type(obj).__module__.split(".")[0]
    mime = "png"

    if isinstance(obj, (str, os.PathLike)):
        path = Path(obj)
        mime = _IMAGE_TYPES.get(path.suffix.lower())
        if mime is None:
            raise ValueError(f"unsupported image file type: {path.suffix!r}")
        data = path.read_bytes()
    elif isinstance(obj, (bytes, bytearray)):
        data = bytes(obj)
    elif kind == "plotly" or module == "plotly" or (isinstance(obj, dict) and "data" in obj):
        import plotly.io as pio          # needs kaleido
        data = pio.to_image(obj, format="png", width=width, height=height, scale=scale)
    else:
        if hasattr(obj, "gcf"):          # the pyplot module
            obj = obj.gcf()
        if not hasattr(obj, "savefig") and hasattr(obj, "figure"):   # an Axes
            obj = obj.figure
        buf = io.BytesIO()
        if hasattr(obj, "savefig"):      # matplotlib Figure
            obj.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
        elif hasattr(obj, "save"):       # PIL Image
            obj.save(buf, format="PNG")
        else:
            raise TypeError(f"cannot turn {type(obj).__name__} into an image")
        data = buf.getvalue()
    return f"data:image/{mime};base64,{base64.b64encode(data).decode('ascii')}"


class Section(_Node):
    def __init__(self, owner, title, key=None):
        self._owner, self.title = owner, title
        self.key = key or _new_key()
        self.blocks: list = []

    def _add(self, block):
        if self._owner._remote:
            state = {k: v for k, v in vars(block).items() if k != "_owner"}
            self._owner._send(("block", self.key, type(block).__name__, state))
            return block
        with self._owner._lock:
            self._owner._index[block.key] = block
            self.blocks.append(block)
            self._owner._touch()
        return block

    def add_text(self, text, mono=False) -> Text:
        return self._add(Text(self._owner, text, mono))

    def add_list(self, items=(), title=None, ordered=False) -> ListBlock:
        return self._add(ListBlock(self._owner, title, [str(i) for i in items], ordered))

    def add_table(self, columns=None, title=None) -> Table:
        return self._add(Table(self._owner, columns, title))

    def add_log(self, title="Log", collapsed=False) -> Log:
        return self._add(Log(self._owner, title, collapsed))

    def add_picture(self, obj, type=None, caption=None, *, dpi=130,
                    width=900, height=500, scale=2, close=False):
        """Embed a snapshot of a figure/image. `type` is optional (auto-detected).

        width/height/scale apply to Plotly, dpi to Matplotlib. close=True closes
        a Matplotlib figure afterwards. A failed export is reported in the report
        rather than crashing your program.
        """
        try:
            with self._owner._export_lock:
                uri = _to_data_uri(obj, type, dpi, width, height, scale)
            block = Picture(self._owner, uri, caption)
        except Exception as exc:
            logging.getLogger("htmllog").warning("picture export failed: %s", exc)
            block = Log(self._owner, caption or "Picture export failed")
            block.entries.append((_now(), "error", f"{exc.__class__.__name__}: {exc}", ""))
        if close and "matplotlib.pyplot" in sys.modules:
            fig = obj[0] if isinstance(obj, tuple) else obj
            sys.modules["matplotlib.pyplot"].close(getattr(fig, "figure", fig))
        return self._add(block)

    def render(self):
        body = "".join(_safe_render(b) for b in self.blocks)
        return f"<section><h2>{_esc(self.title)}</h2>{body}</section>"


def _safe_render(block):
    try:
        return block.render()
    except Exception as exc:
        return f"<p class='tag error'>Could not render block: {_esc(exc)}</p>"


class Tab:
    def __init__(self, owner, name, key=None):
        self._owner, self.name = owner, name
        self.key = key or _new_key()
        self.sections: list[Section] = []
        self.is_crash = False

    def add_section(self, title, *, _reuse=False) -> Section:
        with self._owner._lock:
            sec = Section(self._owner, str(title))
            self.sections.append(sec)
            self._owner._index[sec.key] = sec
            self._owner._touch()
        if self._owner._remote:
            self._owner._send(("section", self.key, sec.key, sec.title, _reuse))
        return sec

    def get_section(self, title=None) -> Section:
        """Named section (created if missing), or the latest one."""
        with self._owner._lock:
            if title is None:
                return (self.sections[-1] if self.sections
                        else self.add_section("General", _reuse=True))
            for sec in self.sections:
                if sec.title == str(title):
                    return sec
            return self.add_section(title, _reuse=True)


class _Handler(logging.Handler):
    def __init__(self, log: Log, level):
        super().__init__(level)
        self.log = log

    def emit(self, record):
        try:
            level = ("critical" if record.levelno >= 50 else "error" if record.levelno >= 40
                     else "warn" if record.levelno >= 30 else "normal" if record.levelno >= 20
                     else "debug")
            details = None
            if record.exc_info:
                details = "".join(traceback.format_exception(*record.exc_info))
            self.log.add_entry(f"{record.name}: {record.getMessage()}", level, details)
        except Exception:
            self.handleError(record)


class HTMLLogger:
    def __init__(self, path="log.html", title="Run log"):
        self._new_locks()
        if hasattr(os, "register_at_fork"):    # a fork can copy a held lock
            os.register_at_fork(after_in_child=self._new_locks)
        self._server = None
        self._installed = False
        self.reset()
        self.configure(path, title)

    # ----- setup ---------------------------------------------------------
    def configure(self, path=None, title=None, autosave_seconds=None, capture_locals=False):
        """autosave_seconds: also save during logging, at most this often (protects
        against hard kills). capture_locals: include local variables in crash
        tracebacks. Leave off if they may hold passwords or keys."""
        if path is not None:
            self.path = Path(path).resolve()
        if title is not None:
            self.title = title
        self.autosave_seconds = autosave_seconds
        self.capture_locals = capture_locals
        return self

    def reset(self):
        with self._lock:
            self.tabs: list[Tab] = []
            self._index: dict = {}
            self.started = _now()
            self.crashed = False
            self._dirty = False
            self._last_save = time.monotonic()

    def _new_locks(self):
        self._lock = threading.RLock()
        self._export_lock = threading.Lock()
        self._send_lock = threading.Lock()
        self._conn = None
        self._warned = False

    # ----- multiprocessing -----------------------------------------------
    @property
    def _remote(self) -> bool:
        return multiprocessing.current_process().name != "MainProcess"

    def enable_multiprocessing(self):
        """Call in the main process before starting workers (fork or spawn)."""
        if self._remote or self._server:
            return self
        authkey = os.urandom(16)
        self._server = Listener(authkey=authkey, backlog=64)
        os.environ[_ENV] = json.dumps([self._server.address, authkey.hex()])
        threading.Thread(target=self._accept, daemon=True, name="htmllog").start()
        return self

    def _accept(self):
        while True:
            try:
                conn = self._server.accept()
            except (OSError, EOFError, multiprocessing.AuthenticationError):
                time.sleep(0.01)
                continue
            threading.Thread(target=self._serve, args=(conn,), daemon=True).start()

    def _serve(self, conn):
        with conn:
            while True:
                try:
                    message = conn.recv()
                except (EOFError, OSError):
                    return
                try:
                    self._apply(*message)
                    reply = None
                except Exception as exc:
                    reply = f"{type(exc).__name__}: {exc}"
                try:
                    conn.send(reply)
                except OSError:
                    return

    def _apply(self, kind, key, *args):
        with self._lock:
            if kind == "tab":
                name, reuse = args
                tab = next((t for t in self.tabs if reuse and t.name == name), None)
                if tab is None:
                    tab = Tab(self, name)
                    self.tabs.append(tab)
                self._index[key] = tab
            elif kind == "section":
                new_key, title, reuse = args
                tab = self._index[key]
                sec = next((s for s in tab.sections if reuse and s.title == title), None)
                self._index[new_key] = sec or tab.add_section(title)
            elif kind == "block":
                cls_name, state = args
                block = globals()[cls_name].__new__(globals()[cls_name])
                block.__dict__.update(state, _owner=self)
                self._index[key]._add(block)
            elif kind == "item":
                self._index[key].add_item(args[0])
            elif kind == "row":
                values, named = args
                self._index[key].add_row(*([values] if values else []), **named)
            elif kind == "entry":
                self._index[key].entries.append(args[0])
            elif kind == "crash":
                self.crashed = self._index[key].is_crash = True
            self._touch()

    def _send(self, message):
        """Send to the main process and wait, so nothing is lost if the worker dies."""
        address = os.environ.get(_ENV)
        if not address:
            if not self._warned:
                self._warned = True
                print("htmllog: worker output dropped; call logger.enable_multiprocessing() "
                      "before starting processes", file=sys.stderr)
            return
        with self._send_lock:
            try:
                if self._conn is None:
                    where, authkey = json.loads(address)
                    where = tuple(where) if isinstance(where, list) else where
                    self._conn = Client(where, authkey=bytes.fromhex(authkey))
                self._conn.send(message)
                reply = self._conn.recv()
            except (OSError, EOFError) as exc:
                self._conn = None
                print(f"htmllog: could not reach the main process: {exc}", file=sys.stderr)
                return
        if reply:
            raise ValueError(reply)

    def capture(self, func):
        """Decorator for worker functions, so their crashes get a Crash tab."""
        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            try:
                return func(*args, **kwargs)
            except Exception:
                if self._remote:   # main process and threads are hooked already
                    self._record_crash(*sys.exc_info(), multiprocessing.current_process().name)
                raise
        return wrapper

    def install(self):
        """Hook uncaught exceptions, SIGTERM and interpreter exit."""
        if self._installed:
            return self
        self._installed = True
        self._pid = os.getpid()
        previous_hook, previous_thread_hook = sys.excepthook, threading.excepthook

        def on_crash(etype, value, tb):
            self._record_crash(etype, value, tb, "main thread")
            previous_hook(etype, value, tb)      # still print to the console

        def on_thread_crash(args):
            if args.exc_type is not SystemExit:
                name = args.thread.name if args.thread else "unknown thread"
                self._record_crash(args.exc_type, args.exc_value, args.exc_traceback, name)
            previous_thread_hook(args)

        sys.excepthook, threading.excepthook = on_crash, on_thread_crash
        atexit.register(self._on_exit)

        # Not in workers: a Python SIGTERM handler there can hang Pool.terminate().
        if (not self._remote
                and threading.current_thread() is threading.main_thread()
                and signal.getsignal(signal.SIGTERM) == signal.SIG_DFL):
            def on_term(signum, frame):
                tab = self.add_tab("Terminated")
                tab.is_crash = True
                tab.add_section("Signal").add_log("Signal").critical(
                    "Process received SIGTERM")
                self.crashed = True
                raise SystemExit(128 + signum)
            signal.signal(signal.SIGTERM, on_term)
            if hasattr(os, "register_at_fork"):     # forked children get the default back
                def restore():
                    if signal.getsignal(signal.SIGTERM) is on_term:
                        signal.signal(signal.SIGTERM, signal.SIG_DFL)
                os.register_at_fork(after_in_child=restore)
        return self

    # ----- structure -----------------------------------------------------
    def add_tab(self, name, *, _reuse=False) -> Tab:
        with self._lock:
            tab = Tab(self, str(name))
            self.tabs.append(tab)
            self._index[tab.key] = tab
            self._touch()
        if self._remote:
            self._send(("tab", tab.key, tab.name, _reuse))
        return tab

    def get_tab(self, name=None) -> Tab:
        """Named tab (created if missing), or the latest non-crash tab."""
        with self._lock:
            for tab in reversed(self.tabs):
                if (name is None and not tab.is_crash) or tab.name == str(name):
                    return tab
            return self.add_tab("Main" if name is None else name, _reuse=True)

    def add_section(self, title, tab=None) -> Section:
        return self.get_tab(tab).add_section(title)

    def get_section(self, title=None, tab=None) -> Section:
        return self.get_tab(tab).get_section(title)

    def handler(self, log: Log | None = None, level=logging.DEBUG) -> logging.Handler:
        """A handler for the standard `logging` module that writes into `log`."""
        if log is None:
            log = self.get_section("Python logging", tab="Logging").add_log("Records")
        return _Handler(log, level)

    # ----- crash and save ------------------------------------------------
    def _record_crash(self, etype, value, tb, where):
        try:
            report = traceback.TracebackException(
                etype, value, tb, capture_locals=self.capture_locals)
            text = "".join(report.format())
            interrupted = issubclass(etype, KeyboardInterrupt)
            with self._lock:
                self.crashed = True
                tab = self.add_tab("Interrupted" if interrupted else "Crash")
                tab.is_crash = True
                if self._remote:
                    self._send(("crash", tab.key))
                sec = tab.add_section(f"{etype.__name__} in {where}")
                sec.add_log("Error").critical(f"{etype.__name__}: {value}")
                sec.add_text(text, mono=True)
            self.save()
        except Exception as exc:     # never hide the original error
            print(f"htmllog: could not record crash: {exc}", file=sys.stderr)

    def _on_exit(self):
        # Forked children must not overwrite the parent's report.
        if self._dirty and os.getpid() == self._pid and not self._remote:
            try:
                for child in multiprocessing.active_children():
                    if not child.daemon:
                        child.join()
                self.save()
            except Exception as exc:
                print(f"htmllog: could not save {self.path}: {exc}", file=sys.stderr)

    def _touch(self):
        self._dirty = True
        if (self.autosave_seconds is not None
                and time.monotonic() - self._last_save >= self.autosave_seconds):
            try:
                self.save()
            except OSError as exc:
                print(f"htmllog: autosave failed: {exc}", file=sys.stderr)

    def save(self, path=None) -> Path:
        if self._remote:          # only the main process writes the report
            return self.path
        with self._lock:
            target = Path(path).resolve() if path else self.path
            target.parent.mkdir(parents=True, exist_ok=True)
            tmp = target.with_name(target.name + ".tmp")
            tmp.write_text(self.render(), encoding="utf-8", errors="replace")
            os.replace(tmp, target)     # never leaves a half-written report
            self._last_save = time.monotonic()
            if path is None:
                self._dirty = False
        return target

    def render(self) -> str:
        with self._lock:
            levels = [e[1] for t in self.tabs for s in t.sections for b in s.blocks
                      if isinstance(b, Log) for e in b.entries]
            errors = sum(lv in ("error", "critical") for lv in levels)
            warns = levels.count("warn")
            nav = "".join(
                f"<button role='tab' data-tab='{i}' class='{'crash' if t.is_crash else ''}'>"
                f"{_esc(t.name)}</button>" for i, t in enumerate(self.tabs))
            panels = "".join(
                f"<div class='panel' role='tabpanel' data-tab='{i}'>"
                f"{''.join(s.render() for s in t.sections) or '<p>This tab is empty.</p>'}</div>"
                for i, t in enumerate(self.tabs))
            status = ("<b class='tag critical'>crashed</b>" if self.crashed
                      else "<b class='tag success'>no crash</b>")
            return _PAGE.format(
                title=_esc(self.title), css=_CSS, js=_JS, nav=nav,
                panels=panels or "<p class='panel'>Nothing was logged.</p>",
                status=status, errors=errors, warns=warns,
                started=self.started, saved=_now())


_PAGE = """<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title><style>{css}</style></head><body>
<header><h1>{title}</h1>
<div class="status">{status}<span>{errors} errors</span><span>{warns} warnings</span>
<span>Started {started}</span><span>Saved {saved}</span></div>
<nav role="tablist">{nav}</nav></header>
<main>{panels}</main>
<script>{js}</script></body></html>"""

_CSS = """
:root{color-scheme:light dark;--bg:#f3f5f8;--card:#fff;--ink:#17212f;--mute:#5d6b7e;
--line:#d9dfe8;--accent:#0b7285;--debug:#6b7280;--normal:#2563a8;--success:#1f7a3f;
--warn:#96600a;--error:#c0302b;--critical:#9d174d}
@media(prefers-color-scheme:dark){:root{--bg:#10151d;--card:#171e29;--ink:#e3e8ef;--mute:#98a4b5;
--line:#2a3444;--accent:#4fc3d9;--debug:#9ca3af;--normal:#76aef0;--success:#5fce85;
--warn:#e8b04b;--error:#ff7b74;--critical:#f472b6}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);
font:14px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif;font-variant-numeric:tabular-nums}
header{background:var(--card);border-bottom:1px solid var(--line);padding:18px 24px 0}
h1{margin:0 0 6px;font-size:22px}h2{margin:0 0 14px;font-size:17px}h3{margin:18px 0 8px;font-size:14px}
.status{display:flex;flex-wrap:wrap;gap:6px 18px;color:var(--mute);margin-bottom:12px}
nav{display:flex;overflow-x:auto}nav button{background:none;border:0;border-bottom:3px solid transparent;
padding:9px 16px;color:var(--mute);font:inherit;cursor:pointer;white-space:nowrap}
nav button[aria-selected=true]{color:var(--ink);border-bottom-color:var(--accent);font-weight:600}
nav button.crash{color:var(--error)}main{max-width:1200px;margin:auto;padding:20px}
section{background:var(--card);border:1px solid var(--line);border-radius:6px;padding:18px;margin-bottom:18px}
.scroll{overflow:auto}.tall{max-height:520px}table{border-collapse:collapse;width:100%}
th,td{text-align:left;padding:6px 10px;border-bottom:1px solid var(--line);vertical-align:top}
th{position:sticky;top:0;background:var(--card);color:var(--mute);cursor:pointer}
.log th{cursor:default}tbody tr:hover{background:color-mix(in srgb,var(--accent) 8%,transparent)}
pre{background:var(--bg);padding:12px;border-radius:4px;overflow:auto;font-size:12.5px}
p,.msg{white-space:pre-wrap;overflow-wrap:anywhere}.msg details,.msg pre{white-space:pre}
.time{white-space:nowrap;color:var(--mute)}.log{margin-top:16px}summary{cursor:pointer;font-weight:600}
small{color:var(--mute);font-weight:400;margin-left:6px}.tools{display:flex;flex-wrap:wrap;gap:6px;margin:10px 0}
input[type=search]{margin-left:auto;background:var(--bg);color:inherit;border:1px solid var(--line);
border-radius:4px;padding:4px 8px}
.tag,.chip{display:inline-block;padding:0 8px;border-radius:4px;border:1px solid currentColor;
font-size:12px;font-weight:600}.chip{background:none;cursor:pointer;padding:3px 9px}
.chip[aria-pressed=false]{opacity:.4;text-decoration:line-through}
.debug{color:var(--debug)}.normal{color:var(--normal)}.success{color:var(--success)}
.warn{color:var(--warn)}.error{color:var(--error)}.critical{color:var(--critical)}
tr[data-level=warn]{background:color-mix(in srgb,var(--warn) 7%,transparent)}
tr[data-level=error],tr[data-level=critical]{background:color-mix(in srgb,var(--error) 9%,transparent)}
figure{margin:14px 0}img{max-width:100%;height:auto;background:#fff;border-radius:4px;cursor:zoom-in}
img.zoom{position:fixed;inset:0;margin:auto;max-height:96vh;max-width:96vw;z-index:9;cursor:zoom-out;
box-shadow:0 0 0 100vmax #000c}figcaption{color:var(--mute)}
"""

_JS = """
const tabs=[...document.querySelectorAll('nav button')],panels=[...document.querySelectorAll('.panel[data-tab]')];
function show(i){if(!tabs[i])i=0;tabs.forEach((t,n)=>t.setAttribute('aria-selected',n==i));
panels.forEach((p,n)=>p.hidden=n!=i)}
tabs.forEach((t,i)=>t.onclick=()=>{history.replaceState(null,'','#tab-'+i);show(i)});
const crash=tabs.findIndex(t=>t.classList.contains('crash'));
show(location.hash?+location.hash.slice(5):Math.max(crash,0));
document.querySelectorAll('.log').forEach(log=>{
 const chips=[...log.querySelectorAll('.chip')],box=log.querySelector('input');
 function apply(){const off=chips.filter(c=>c.ariaPressed==='false').map(c=>c.dataset.filter),q=box.value.toLowerCase();
  log.querySelectorAll('tbody tr').forEach(r=>r.hidden=off.includes(r.dataset.level)||!r.textContent.toLowerCase().includes(q))}
 chips.forEach(c=>c.onclick=()=>{c.ariaPressed=c.ariaPressed==='false'?'true':'false';apply()});box.oninput=apply});
document.querySelectorAll('section .scroll:not(.tall) th').forEach(th=>{
 const sort=()=>{const body=th.closest('table').tBodies[0],i=th.cellIndex,d=th.dataset.d=th.dataset.d==1?-1:1;
  body.append(...[...body.rows].sort((a,b)=>d*a.cells[i].textContent.localeCompare(b.cells[i].textContent,undefined,{numeric:true})))};
 th.onclick=sort;th.onkeydown=e=>{if(e.key==='Enter')sort()}});
document.querySelectorAll('figure img').forEach(im=>im.onclick=()=>im.classList.toggle('zoom'));
"""

logger = HTMLLogger().install()