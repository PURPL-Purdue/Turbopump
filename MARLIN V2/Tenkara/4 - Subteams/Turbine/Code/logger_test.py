"""Demo. Run `python example.py`, or `python example.py --crash`."""
import logging
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from turbine_design.htmllog import logger

logger.configure("demo_report.html", title="Solver run")

sec = logger.add_tab("Overview").add_section("Setup")
sec.add_list(["Mesh: 120 x 40", "Scheme: Roe, 2nd order", "CFL: 0.8"], title="Settings")
tbl = sec.add_table(["iteration", "residual", "converged"], title="Residual history")
for i in range(1, 8):
    tbl.add_row(i * 100, 10.0 ** -i, i > 5)

log = sec.add_log("Events")
log.info("Run started")
log.success("Mesh loaded")
log.warn("Skewness above 0.8 in 3 cells")
try:
    1 / 0
except ZeroDivisionError:
    log.exception("Post-processing step failed")

# Standard-library logging can feed the report too
py = logging.getLogger("solver")
py.setLevel(logging.DEBUG)
py.addHandler(logger.handler())
py.debug("Allocated work arrays")

plots = logger.add_tab("Plots")
x = np.linspace(0, 2 * np.pi, 200)
fig, ax = plt.subplots(figsize=(8, 3.5))
ax.plot(x, np.sin(x))
ax.set_title("sin(x)")
plots.add_section("Matplotlib").add_picture((fig, ax), caption="Matplotlib figure", close=True)

try:
    import plotly.graph_objects as go
except ImportError:
    pass
else:
    pfig = go.Figure(go.Scatter(x=x, y=np.cos(x)))
    plots.add_section("Plotly").add_picture(pfig, caption="Plotly figure (needs kaleido)")

if "--crash" in sys.argv:
    raise RuntimeError("Solver diverged at iteration 812")

from multiprocessing import Pool
from turbine_design.htmllog import logger

@logger.capture                      # gives worker exceptions a Crash tab
def solve(case, log, table):
    log.info(f"solving {case}")
    table.add_row(case, case**2)

if __name__ == "__main__":
    logger.enable_multiprocessing()
    sec = logger.add_tab("Sweep").add_section("Cases")
    log, table = sec.add_log(), sec.add_table(["case", "result"])

    with Pool(4) as pool:
        pool.starmap(solve, [(i, log, table) for i in range(100)])