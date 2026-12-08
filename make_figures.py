"""Figures 1-3 of the report, from the tables written by compute_metrics.py.

  fig1_window_stacks.png      speed, Bz, Dst and hourly >2 MeV flux for each window
  fig2_speed_and_fluence.png  speed distributions and cumulative fluence
  fig3_nov2025_dst_model.png  observed and modeled Dst, 10-16 November 2025

Run from the repository root: python make_figures.py
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import ALERT_PFU, COLORS, FIGS, INK, MUTED, ORDER, SHADE, WORK, proton_events, set_plot_style

TITLE = {"B": "2023: Sep-Nov (before maximum)", "A": "2025: Sep-Nov (after maximum)", "C": "2026: Sep 1-Nov 15"}
LABEL = {"B": "Sep-Nov 2023", "A": "Sep-Nov 2025", "C": "Sep 1-Nov 15 2026"}


def shade_events(ax, events, t0=None, t1=None, alpha=0.45, label=None):
    """Gray band for each proton event that overlaps [t0, t1]. The label goes on the first band only."""
    for _, e in events.iterrows():
        a, b = pd.Timestamp(e.start_utc), pd.Timestamp(e.end_utc)
        if (t1 is None or a <= t1) and (t0 is None or b >= t0):
            ax.axvspan(a, b, color=SHADE, alpha=alpha, lw=0, label=label)
            label = None


def fig1(omni, goes, pe):
    fig, ax = plt.subplots(4, 3, figsize=(16, 8.5), sharey="row")
    rows = [("flow_speed_kms", "Solar wind speed (km/s)"), ("bz_gsm_nT", "IMF Bz GSM (nT)"), ("dst_nT", "Dst (nT)")]
    for j, k in enumerate(ORDER):
        year = omni[k].index[0].year
        x0, x1 = pd.Timestamp(f"{year}-09-01", tz="UTC"), pd.Timestamp(f"{year}-12-01", tz="UTC")
        for i, (col, label) in enumerate(rows):
            ax[i, j].plot(omni[k].index, omni[k][col], color=COLORS[k], lw=0.9)
            if j == 0:
                ax[i, j].set_ylabel(label)
        ax[0, j].axhline(500, color=MUTED, lw=0.8, ls="--")
        ax[0, j].set_title(TITLE[k])
        ax[1, j].axhline(0, color=MUTED, lw=0.6)

        flux = goes[k].flux_pfu.resample("1h").mean()
        ax[3, j].plot(flux.index, flux, color=COLORS[k], lw=0.9)
        ax[3, j].set_yscale("log")
        ax[3, j].set_ylim(1, 5e4)
        ax[3, j].axhline(ALERT_PFU, color=MUTED, lw=0.8, ls="--")

        for i in range(4):
            shade_events(ax[i, j], pe[pe.window == k])
            ax[i, j].set_xlim(x0, x1)
            ax[i, j].xaxis.set_major_locator(mdates.MonthLocator())
            ax[i, j].xaxis.set_major_formatter(mdates.DateFormatter("%b %-d"))
            if i < 3:
                ax[i, j].tick_params(labelbottom=False)
    ax[3, 0].set_ylabel(">2 MeV electron flux (pfu)")
    ax[0, 0].text(0.01, 0.93, "dashed: 500 km/s", transform=ax[0, 0].transAxes, color=MUTED, fontsize=12, va="top")
    ax[3, 0].text(0.01, 0.07, "dashed: 1000 pfu alert level; gray: solar proton events",
                  transform=ax[3, 0].transAxes, color=MUTED, fontsize=12)
    fig.tight_layout()
    fig.savefig(FIGS + "fig1_window_stacks.png", dpi=140)
    plt.close(fig)


def fig2(omni, goes):
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    bins = np.arange(250, 1000, 25)
    for k in ORDER:
        v = omni[k].flow_speed_kms.dropna()
        h, _ = np.histogram(v, bins=bins)
        ax[0].step(bins[:-1], 100 * h / len(v), where="post", color=COLORS[k], lw=2,
                   label=f"{LABEL[k]}: {100 * (v > 500).mean():.0f}% of hours above 500 km/s")
    ax[0].axvline(500, color=MUTED, lw=0.8, ls="--")
    ax[0].set_xlabel("Solar wind speed (km/s), 25 km/s bins")
    ax[0].set_ylabel("Share of valid hours (%)")
    ax[0].set_title("Solar wind speed distribution at L1")
    ax[0].legend(frameon=False, fontsize=11, loc="upper right")

    for k in ORDER:
        g = goes[k]
        f = g.flux_pfu.where(~g.sep).fillna(0)  # missing samples count as zero: lower bound
        cum = (f * 300).cumsum()
        days = (cum.index - cum.index[0]).total_seconds() / 86400
        ax[1].plot(days, cum, color=COLORS[k], lw=2)
        ax[1].text(days[-1] + 0.8, cum.iloc[-1], LABEL[k], color=INK, va="center", fontsize=11)
    ax[1].set_xlim(0, 104)
    ax[1].set_xlabel("Days since Sep 1")
    ax[1].set_ylabel("Cumulative >2 MeV fluence (electrons cm$^{-2}$ sr$^{-1}$)")
    ax[1].set_title("Cumulative >2 MeV electron fluence, GOES East")
    fig.tight_layout()
    fig.savefig(FIGS + "fig2_speed_and_fluence.png", dpi=140)
    plt.close(fig)


def fig3(omni, pe):
    s = omni["A"].loc["2025-11-10":"2025-11-16"]
    fig, ax = plt.subplots(figsize=(10, 4.5))
    ax.plot(s.index, s.dst_nT, color=INK, lw=2, label="Observed Dst (Kyoto provisional)")
    ax.plot(s.index, s.dst_model, color=COLORS["A"], lw=2, label="O'Brien-McPherron model (OMNI V, Bz, pressure)")
    shade_events(ax, pe[pe.window == "A"], s.index[0], s.index[-1], alpha=0.35, label="Solar proton event")
    ax.set_ylabel("Dst (nT)")
    ax.set_title("12 November 2025 storm: measured and modeled Dst")
    ax.legend(frameon=False, loc="lower right")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %-d"))
    ax.set_xlim(s.index[0], s.index[-1])
    fig.tight_layout()
    fig.savefig(FIGS + "fig3_nov2025_dst_model.png", dpi=140)
    plt.close(fig)


set_plot_style()
omni = {k: pd.read_pickle(WORK + f"o_{k}.pkl") for k in ORDER}
goes = {k: pd.read_pickle(WORK + f"g_{k}.pkl") for k in ORDER}
pe = proton_events()
fig1(omni, goes, pe)
fig2(omni, goes)
fig3(omni, pe)
print("wrote figures 1-3 to", FIGS)
