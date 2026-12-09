"""Interactive CSV plotter: pick columns, plot type, and axis/title labels."""
import sys
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
CSV_PATH = Path(sys.argv[1]) if len(sys.argv) > 1 else SCRIPT_DIR / "TestMatrix_Outputs.csv"

SEPARATOR_KEY_COLS=["P_IPA_psi"]
SECTION_NAMES={}

def load_sections(path):
    """Read the CSV and return a list of DataFrames, one per section."""
    df = pd.read_csv(path)
    is_sep = df[SEPARATOR_KEY_COLS].isna().all(axis=1)
    section_no = is_sep.cumsum()  # goes up by 1 at every separator row
    keep = ~is_sep
    return [g.reset_index(drop=True) for _, g in df[keep].groupby(section_no[keep])]

def ask(prompt, default=None):
    """Prompt the user; return default if they just press Enter."""
    suffix = f" [{default}]" if default else ""
    answer = input(f"{prompt}{suffix}: ").strip()
    return answer or default


def pick_column(df, prompt, numeric_only=True):
    """Ask for a column by name or number until a valid one is given."""
    cols = list(df.select_dtypes("number").columns) if numeric_only else list(df.columns)
    while True:
        choice = input(f"{prompt} (name or number): ").strip()
        if choice.isdigit() and 0 <= int(choice) < len(cols):
            return cols[int(choice)]
        if choice in cols:
            return choice
        print("  Not a valid column. Try again.")


def pick_sections(sections):
    """Ask which sections to plot. Enter = all."""
    print("\nSections found:")
    for i, s in enumerate(sections, 1):
        print(f"  {i}: {len(s)} rows")
    raw = ask("Sections to plot (e.g. 1,3 or 'all')", "all")
    if raw.lower() == "all":
        return list(range(1, len(sections) + 1))
    chosen = [int(t) for t in raw.replace(" ", "").split(",")
              if t.isdigit() and 1 <= int(t) <= len(sections)]
    if not chosen:
        sys.exit("No valid sections selected.")
    return chosen

def main():
    sections = load_sections(CSV_PATH)
    numeric_cols = list(pd.concat(sections).select_dtypes("number").columns)

    print("\nAvailable numeric columns:")
    for i, c in enumerate(numeric_cols):
        print(f"  {i:>2}: {c}")

    # --- Column selection ---
    x_col = pick_column(pd.concat(sections, ignore_index=True), "\nX-axis column")
    y_raw = input("Y-axis column(s), comma-separated (names or numbers): ").split(",")
    y_cols = []
    for item in (s.strip() for s in y_raw if s.strip()):
        if item.isdigit() and int(item) < len(numeric_cols):
            y_cols.append(numeric_cols[int(item)])
        elif item in numeric_cols:
            y_cols.append(item)
        else:
            print(f"  Skipping unknown column: {item}")
    if not y_cols:
        sys.exit("No valid Y columns selected.")

    chosen = pick_sections(sections)

    print("\nLegend names (Press enter for default):")
    names = {}
    for n in chosen:
        default = SECTION_NAMES.get(n, f"Section{n}")
        names[n] = ask(f"Name for section {n}", default)

    # --- Labels ---
    title = ask("Plot title", f"{', '.join(y_cols)} vs {x_col}")
    xlabel = ask("X-axis label", x_col)
    ylabel = ask("Y-axis label", ", ".join(y_cols))

    colors = plt.cm.tab10.colors
    markers = ["o", "s", "^", "D", "v", "P", "X"]
    multi_y = len(y_cols) > 1

    # --- Plot ---
    fig, ax = plt.subplots(figsize=(8, 5))
    for k, n in enumerate(chosen):
        data = sections[n - 1]
        name = names[n]
        for j, y in enumerate(y_cols):
            if multi_y:   # color = section, marker = y column
                marker, label = markers[j % len(markers)], f"{name}: {y}"
            else:         # color AND marker = section
                marker, label = markers[k % len(markers)], name
            ax.plot(data[x_col], data[y], color=colors[k % len(colors)],linewidth=1.2, alpha=0.7, zorder=1)
            ax.scatter(data[x_col], data[y], label=label, marker=marker,
                       color=colors[k % len(colors)], s=45,
                       edgecolor="black", linewidth=0.4)
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="best")
    fig.tight_layout()

    save = ask("Save to file? Enter filename (e.g. plot.png) or leave blank to just show")
    if save:
        fig.savefig(save, dpi=200)
        print(f"Saved to {save}")
    plt.show()


if __name__ == "__main__":
    main()


