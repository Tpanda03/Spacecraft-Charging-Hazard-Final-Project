"""Settings shared by the analysis scripts: study windows, folders, proton events and plot style."""
import os

import pandas as pd

DATA = "data/"
WORK = "work/"
FIGS = "figures/"

# Window keys match the input file names (omni_A.csv, goes_e2_A.csv, ...).
YEARS = {"B": 2023, "A": 2025, "C": 2026}
WINDOWS = {
    "B": ("2023-09-01", "2023-11-30"),
    "A": ("2025-09-01", "2025-11-30"),
    "C": ("2026-09-01", "2026-11-15"),
}
ORDER = "BAC"  # chronological: 2023, 2025, 2026

ALERT_PFU = 1000  # SWPC >2 MeV electron alert level

COLORS = {"B": "#eb6834", "A": "#2a78d6", "C": "#1baf7a"}
INK, MUTED, SURFACE, GRID, SHADE = "#0b0b0b", "#52514e", "#fcfcfb", "#e4e3df", "#b9b8b2"


def proton_events():
    """S1-level (>10 MeV, >= 10 pfu) proton events. Uses the SWPC list if it is in data/,
    otherwise the SGPS-derived list written by prepare_goes.py."""
    path = DATA + "proton_events.csv"
    if not os.path.exists(path):
        path = DATA + "proton_events_sgps.csv"
    print("proton events from", path)
    pe = pd.read_csv(path)
    return pe[pe.threshold.str.contains("S1")]


def set_plot_style():
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "axes.edgecolor": GRID,
        "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "axes.spines.top": False, "axes.spines.right": False,
        "font.size": 13, "axes.titlesize": 14, "axes.titleweight": "bold", "axes.titlelocation": "left",
    })
