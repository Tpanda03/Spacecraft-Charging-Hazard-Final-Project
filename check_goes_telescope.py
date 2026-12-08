"""Which MPS-HI telescope does SWPC use for its >2 MeV electron alerts?

Compares each telescope's daily maximum with the "yesterday maximum" quoted in the SWPC
continuation messages (data/alerts.csv), and looks at the fill values in the 2023 GOES-16 file.
Telescope 4 matches with a median ratio of 1.00 in 2023 and 2025. Several 2026 messages quote a
same-day maximum, so the previous-day comparison does not apply there.

Run from the repository root: python check_goes_telescope.py
"""
import os
import sys

import numpy as np
import pandas as pd

from common import ALERT_PFU, DATA, ORDER

TELS = [f"flux_etel{i}" for i in range(1, 6)]

if not os.path.exists(DATA + "alerts.csv"):
    sys.exit("data/alerts.csv not found; this check needs the SWPC alert messages.")
alerts = pd.read_csv(DATA + "alerts.csv")


def first_crossing(day, col):
    above = day[col] >= ALERT_PFU
    return above.idxmax().strftime("%H:%M") if above.any() else "none"


for k in ORDER:
    g = pd.read_csv(DATA + f"goes_e2_{k}.csv", parse_dates=["time_utc"]).set_index("time_utc")
    dmax = g[TELS].resample("1D").max()

    # continuation messages, matched to the day they describe
    c = alerts[(alerts.window == k) & alerts.yesterday_max_flux_pfu.notna()].copy()
    c["day"] = pd.to_datetime(c.issue_time_utc).dt.floor("1D") - pd.Timedelta(days=1)
    c = c[c.day.isin(dmax.index)].reset_index(drop=True)
    m = dmax.loc[list(c.day)]
    quoted = c.yesterday_max_flux_pfu.values

    print(f"\n{k}: n={len(c)} continuation msgs; ratio (telescope daily max / SWPC yesterday max): "
          "median, and median |log10 ratio|")
    for t in TELS:
        r = m[t].values / quoted
        r = r[np.isfinite(r)]
        print(f"  {t}: n={len(r)} median ratio {np.median(r):.2f}  "
              f"IQR {np.percentile(r, 25):.2f}-{np.percentile(r, 75):.2f}  "
              f"med|log10| {np.median(np.abs(np.log10(r))):.3f}")

    # does the best telescope change with the yaw-flip state?
    yaw = g.yaw_flip_flag.resample("1D").median().loc[list(c.day)].values
    for yv in np.unique(yaw[~np.isnan(yaw)]):
        s = yaw == yv
        ratios = "  ".join(f"T{i + 1} {np.nanmedian(m[t].values[s] / quoted[s]):.2f}" for i, t in enumerate(TELS))
        print(f"  yaw={yv:.0f} n={s.sum()}: " + ratios)

    # time of the first ALERT against each telescope's first crossing that day
    first_alerts = alerts[(alerts.window == k) & (alerts.alert_type == "ALERT")].head(4)
    for _, row in first_alerts.iterrows():
        t0 = pd.Timestamp(row.threshold_reached_or_begin_utc)
        day = g.loc[t0.floor("1D"):t0.floor("1D") + pd.Timedelta(hours=23, minutes=59)]
        crossings = {t[-1]: first_crossing(day, t) for t in TELS}
        print("   alert", t0.strftime("%m-%d %H:%M"), "first >=1000 per telescope", crossings)

    fill = g.flux_etel4.isna()
    by_hour = g[fill].index.hour.value_counts().sort_index().to_dict() if k == "B" else ""
    print(f"  fill T4 {fill.sum()}; fills by UT hour (top): {by_hour}")
    if k == "B":
        before = g.flux_etel4.shift(1)[fill & g.flux_etel4.shift(1).notna()]
        print("  value just before a fill run: median %.1f, 90th pct %.1f, max %.1f"
              % (before.median(), before.quantile(.9), before.max()))
        print("  lowest nonfill values quantiles", g.flux_etel4.quantile([.01, .05, .1]).round(1).to_dict())
        dd = g.flux_etel4.resample("1D").agg(["count", "max"])
        low = dd["count"] < 144
        print("  days with <144 valid samples:", low.sum(),
              "; of those, days with max>=1000:", (low & (dd["max"] >= ALERT_PFU)).sum())
        print("  fill fraction when any other telescope valid:", (fill & g[TELS].notna().any(axis=1)).sum())
