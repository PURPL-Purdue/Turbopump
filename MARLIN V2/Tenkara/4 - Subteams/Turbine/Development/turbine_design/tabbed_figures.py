"""
Helper for creating figures as tabs in a window
Source of this code is from a stack overflow post: https://stackoverflow.com/a/58019900
"""

"""Plot window that runs in its own process, so it stays responsive while your script works.

Keep this in its own file and use:  from tabbed_figures import plotWindow
"""
import pickle
import subprocess
import sys
import threading
import traceback
from io import BytesIO

import matplotlib.pyplot as plt


class plotWindow():
    """Used by your script. Opens the window immediately and sends figures to it."""

    def __init__(self, window_title="plot window"):
        self.figure_handles = []
        self.process = subprocess.Popen(
            [sys.executable, __file__, window_title], stdin=subprocess.PIPE)

    def _send(self, *message):
        if self.process.poll() is not None:
            print("Plot window is closed, so nothing was sent.")
            return
        try:
            pickle.dump(message, self.process.stdin)
            self.process.stdin.flush()
        except OSError:
            print("Plot window is closed, so nothing was sent.")

    def addPlot(self, title, figure):
        plt.close(figure)  # the window shows its own copy
        self.figure_handles.append(figure)
        try:
            data = pickle.dumps(figure)
        except Exception as error:
            print(f"Could not send figure '{title}': {error}")
            data = None  # still add an entry so that tab numbers stay correct
        self._send("add", title, data)

    def editTabTitle(self, tab_index=-1, new_title="example"):
        self._send("rename", tab_index, new_title)

    def show(self):
        """Wait until the window is closed. Call this at the end of your script."""
        self.process.wait()


# Everything below runs only in the window's process

STYLE = """
QMainWindow, QSplitter { background: #e9edf1; }
QListWidget { background: #e9edf1; border: none; outline: none; padding: 6px; }
QListWidget::item { color: #34404c; border: 2px solid transparent;
                    border-radius: 6px; padding: 6px; }
QListWidget::item:hover { background: #dde3e9; }
QListWidget::item:selected { background: white; color: #10202f;
                             border-color: #2f6f9f; }
QWidget#page, QToolBar { background: white; border: none; }
QToolBar QLabel { color: #34404c; }
QSplitter::handle { background: #cfd6dd; }
"""


def run_window(window_title):
    from PySide6.QtCore import Qt, QSize, QObject, Signal
    from PySide6.QtGui import QIcon, QKeySequence, QPixmap, QShortcut
    from PySide6.QtWidgets import (QApplication, QListView, QListWidget, QListWidgetItem,
                                   QMainWindow, QSplitter, QStackedWidget, QVBoxLayout,
                                   QWidget)
    import matplotlib
    matplotlib.use("QtAgg")
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
    from matplotlib.backends.backend_qtagg import NavigationToolbar2QT as NavigationToolbar

    app = QApplication(sys.argv[:1])
    window = QMainWindow()
    window.setWindowTitle(window_title)
    window.setStyleSheet(STYLE)

    sidebar = QListWidget()
    sidebar.setViewMode(QListView.IconMode)
    sidebar.setFlow(QListView.TopToBottom)
    sidebar.setWrapping(False)
    sidebar.setMovement(QListView.Static)
    sidebar.setResizeMode(QListView.Adjust)
    sidebar.setIconSize(QSize(180, 120))
    sidebar.setSpacing(4)
    sidebar.setWordWrap(True)
    sidebar.setMinimumWidth(150)

    pages = QStackedWidget()
    sidebar.currentRowChanged.connect(pages.setCurrentIndex)

    splitter = QSplitter(Qt.Horizontal)
    splitter.addWidget(sidebar)
    splitter.addWidget(pages)
    splitter.setStretchFactor(1, 1)
    splitter.setSizes([220, 1060])
    window.setCentralWidget(splitter)

    def step(offset):
        if sidebar.count():
            sidebar.setCurrentRow((sidebar.currentRow() + offset) % sidebar.count())

    for keys, action in (("Ctrl+PgDown", lambda: step(1)),
                         ("Ctrl+PgUp", lambda: step(-1)),
                         ("Ctrl+B", lambda: sidebar.setVisible(sidebar.isHidden()))):
        QShortcut(QKeySequence(keys), window).activated.connect(action)

    def add(title, data):
        page = QWidget()
        page.setObjectName("page")
        page.setAttribute(Qt.WA_StyledBackground, True)
        layout = QVBoxLayout(page)
        item = QListWidgetItem(title)
        item.setTextAlignment(Qt.AlignHCenter)
        item.setToolTip(title)

        try:
            figure = pickle.loads(data)
            if figure.get_layout_engine() is None:
                figure.subplots_adjust(left=0.05, right=0.99, bottom=0.05,
                                       top=0.91, wspace=0.2, hspace=0.2)
            canvas = FigureCanvas(figure)
            layout.addWidget(NavigationToolbar(canvas, page))
            layout.addWidget(canvas, stretch=1)
            buffer = BytesIO()
            figure.savefig(buffer, format="png", dpi=360 / figure.get_figwidth())
            pixmap = QPixmap()
            pixmap.loadFromData(buffer.getvalue())
            item.setIcon(QIcon(pixmap))
        except Exception:
            print(f"Problem displaying figure '{title}':", file=sys.stderr)
            traceback.print_exc()

        pages.addWidget(page)
        sidebar.addItem(item)
        if sidebar.count() == 1:
            sidebar.setCurrentRow(0)

    def handle(message):
        if message[0] == "add":
            add(*message[1:])
        else:
            index, title = message[1:]
            item = sidebar.item(index if index >= 0 else sidebar.count() - 1)
            if item is not None:
                item.setText(title)
                item.setToolTip(title)

    class Inbox(QObject):
        received = Signal(object)

    inbox = Inbox()
    inbox.received.connect(handle, Qt.QueuedConnection)

    def listen():
        try:
            while True:
                inbox.received.emit(pickle.load(sys.stdin.buffer))
        except (EOFError, pickle.UnpicklingError):
            pass  # your script has finished, and the window stays open

    threading.Thread(target=listen, daemon=True).start()
    window.resize(1280, 900)
    window.show()
    app.exec()


if __name__ == "__main__":
    run_window(sys.argv[1] if len(sys.argv) > 1 else "plot window")