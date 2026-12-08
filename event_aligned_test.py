"""Event-aligned (superposed-epoch) test of >2 MeV exceedance days after stream onset, with a
random-onset baseline (Table 3, Figures 4 and 5). Run after compute_metrics.py and classify_streams.py.
Run from the repository root: python event_aligned_test.py

Uses work/g_<window>.pkl from compute_metrics.py (telescope-4 flux with the proton-event mask)
and work/streams_classified.csv. An exceedance day is a UT day with any valid 5-min sample at
or above 1000 pfu. For each stream with onset inside a window, days -3 to +10 relative to the
onset day are labelled; days outside the window or without valid data are left out.

Random baseline: 3000 trials. In each trial, for every window, the same number of onset days as
observed is drawn from that window's days without replacement (numpy Generator, seed 552).
One-sided p-values: days +3..+7, fraction of trials with a pooled rate >= observed;
days 0..2, fraction of trials with a pooled rate <= observed. Each category is tested against
trials that draw that category's own number of onsets per window.

Writes work/event_aligned.json and figures/fig4_daily_flux.png, figures/fig5_event_aligned.png.
"""
import json
import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import ALERT_PFU, COLORS, FIGS, GRID, INK, MUTED, ORDER, WORK, set_plot_style

W = ORDER  # the order matters: random onsets are drawn window by window from one generator
LAGS = np.arange(-3, 11)
NTRIAL = 3000
SEED = 552
NAME = {"B": "2023 · GOES-16", "A": "2025 · GOES-19", "C": "2026 · GOES-19"}

exc, dmax = {}, {}
for k in W:
    g = pd.read_pickle(WORK + f"g_{k}.pkl")
    f = g.flux_pfu.where(~g.sep)
    d = f.resample("1D").max()
    dmax[k] = d
    exc[k] = (d >= ALERT_PFU).astype(float).where(d.notna())          # NaN = no valid data that day

CLS = WORK + "streams_classified.csv"
if not os.path.exists(CLS):
    CLS = WORK + "streams.csv"  # classify_streams.py has not been run
print("streams from", CLS)
s = pd.read_csv(CLS)
if "category" not in s:
    s["category"] = "unclassified"
for c in ("onset_utc", "peak_time_utc", "end_utc"):
    s[c] = pd.to_datetime(s[c], utc=True)
s = s[s.onset_in_window].copy()
s["onset_day"] = s.onset_utc.dt.floor("1D")


def matrix(onsets_by_window):
    """rows = onsets, cols = lags; NaN where the day is outside the window or invalid."""
    rows = []
    for k, days in onsets_by_window.items():
        e = exc[k]
        if e.index.tz is None:
            e = e.tz_localize("UTC")
        for d0 in days:
            rows.append([e.get(d0 + pd.Timedelta(days=int(L)), np.nan) for L in LAGS])
    return np.array(rows, float).reshape(-1, len(LAGS))


def pooled(m, lo, hi):
    sel = (LAGS >= lo) & (LAGS <= hi)
    v = m[:, sel]
    return np.nanmean(v) if np.isfinite(v).any() else np.nan


def window_days(k):
    idx = exc[k].index
    return idx.tz_localize("UTC") if idx.tz is None else idx


def run(group):
    obs_on = {k: list(group[group.window == k].onset_day) for k in W}
    if len(group) == 0:
        return dict(n_streams=0, obs_0_2=float("nan"), obs_3_7=float("nan"), random_0_2_median=float("nan"),
                    random_3_7_median=float("nan"), p_0_2=float("nan"), p_3_7=float("nan"))
    m = matrix(obs_on)
    res = dict(n_streams=int(len(group)),
               observed_by_lag={int(L): (None if np.isnan(x) else round(float(x), 3))
                                for L, x in zip(LAGS, np.nanmean(m, axis=0))},
               obs_0_2=round(float(pooled(m, 0, 2)), 3), obs_3_7=round(float(pooled(m, 3, 7)), 3))
    rng = np.random.default_rng(SEED)
    r02, r37, lagm = [], [], []
    for _ in range(NTRIAL):
        on = {k: list(rng.choice(window_days(k), size=len(obs_on[k]), replace=False)) for k in W}
        rm = matrix(on)
        r02.append(pooled(rm, 0, 2))
        r37.append(pooled(rm, 3, 7))
        with warnings.catch_warnings():  # a lag can be outside every window in a trial
            warnings.simplefilter("ignore", RuntimeWarning)
            lagm.append(np.nanmean(rm, axis=0))
    r02, r37, lagm = np.array(r02), np.array(r37), np.array(lagm)
    res.update(random_0_2_median=round(float(np.nanmedian(r02)), 3),
               random_3_7_median=round(float(np.nanmedian(r37)), 3),
               p_0_2=round(float(np.nanmean(r02 <= res["obs_0_2"])), 4),
               p_3_7=round(float(np.nanmean(r37 >= res["obs_3_7"])), 4),
               random_by_lag={int(L): [round(float(q), 3) for q in np.nanpercentile(lagm[:, i], [2.5, 50, 97.5])]
                              for i, L in enumerate(LAGS)})
    return res


out = {"all": run(s)}
for k in W:
    out[f"window_{k}"] = run(s[s.window == k])
for cat in ("clean", "stream + CME", "CME-dominated"):
    out[cat] = run(s[s.category == cat])
# inside vs outside stream intervals (calendar days)
allst = pd.read_csv(CLS)
for c in ("onset_utc", "end_utc"):
    allst[c] = pd.to_datetime(allst[c], utc=True)
io = {}
for k in W:
    e = exc[k].copy()
    if e.index.tz is None:
        e.index = e.index.tz_localize("UTC")
    inside = pd.Series(False, index=e.index)
    for _, r in allst[allst.window == k].iterrows():
        inside[(inside.index + pd.Timedelta(hours=23, minutes=59) >= r.onset_utc) & (inside.index <= r.end_utc)] = True
    io[k] = dict(inside=round(float(e[inside].mean()), 3), outside=round(float(e[~inside].mean()), 3))
out["inside_outside"] = io
out["seed"] = SEED; out["trials"] = NTRIAL
with open(WORK + "event_aligned.json", "w") as fh:
    json.dump(out, fh, indent=1)

for key in ["all", "window_B", "window_A", "window_C", "clean", "stream + CME", "CME-dominated"]:
    r = out[key]
    print(f"{key:14s} n={r['n_streams']:2d}  days0-2 {r['obs_0_2']:.2f} vs {r['random_0_2_median']:.2f} (p={r['p_0_2']})"
          f"   days3-7 {r['obs_3_7']:.2f} vs {r['random_3_7_median']:.2f} (p={r['p_3_7']})")
print("inside/outside streams:", io)

# Figure 4: daily peak flux with stream intervals
set_plot_style()
fig, ax = plt.subplots(3, 1, figsize=(11, 7))
for i, k in enumerate(W):
    d = dmax[k]; x = (d.index - d.index[0]).days
    ax[i].semilogy(x, d.values, color=INK, lw=1)
    hi = d >= ALERT_PFU
    ax[i].semilogy(x[hi.values], d[hi].values, "o", color=COLORS["A"], ms=4)
    ax[i].axhline(ALERT_PFU, color=MUTED, ls="--", lw=0.8)
    t0 = d.index[0] if d.index.tz is not None else d.index[0].tz_localize("UTC")
    for _, r in allst[allst.window == k].iterrows():
        a = (r.onset_utc - t0).total_seconds() / 86400; b = (r.end_utc - t0).total_seconds() / 86400
        ax[i].axvspan(max(a, 0), max(b, 0), color=GRID, lw=0)
    ax[i].set_xlim(0, 91)
    ax[i].set_ylabel("pfu")
    ax[i].set_title(NAME[k])
ax[-1].set_xlabel("Days since 1 September")
fig.tight_layout()
fig.savefig(FIGS + "fig4_daily_flux.png", dpi=200)
plt.close(fig)

# Figure 5: event-aligned exceedance fraction with the random-onset range
r = out["all"]
obs = [r["observed_by_lag"][int(L)] for L in LAGS]
band = np.array([r["random_by_lag"][int(L)] for L in LAGS])
fig, ax = plt.subplots(figsize=(10, 4.2))
ax.axvspan(2.5, 7.5, color=GRID, alpha=0.6, lw=0)
ax.errorbar(LAGS, band[:, 1], yerr=[band[:, 1] - band[:, 0], band[:, 2] - band[:, 1]], fmt="_", color=MUTED,
            capsize=4, label="Random onsets: median and 95% range")
ax.plot(LAGS, obs, "o-", color=COLORS["A"], lw=2, label="Observed, after stream onsets")
ax.axvline(0, color=MUTED, ls=":", lw=0.8)
ax.set_xticks(LAGS)
ax.set_xlabel("Days from stream onset")
ax.set_ylabel("Fraction with a day ≥ 1000 pfu")
ax.set_ylim(0, 1)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(FIGS + "fig5_event_aligned.png", dpi=200)
plt.close(fig)
print("wrote work/event_aligned.json, figures/fig4_daily_flux.png, figures/fig5_event_aligned.png")
