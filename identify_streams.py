"""Identify high-speed stream (HSS) onsets in OMNI hourly data with the Grandin et al. (2019)
criteria. Writes work/streams.csv. Run after compute_metrics.py (it does not need its output).
Run from this folder: python identify_streams.py

Input (data/): omni_search_2023.csv, omni_search_2025.csv, omni_search_2026.csv
  Hourly OMNI for 20 July to 5 December of each year, columns:
    time_utc, flow_speed_kms, b_mag_nT
  b_mag_nT is the OMNI "field magnitude average |B|" (word 9 of the hourly OMNI2 record).
  The window CSVs used by compute_metrics.py do not contain |B|, so these are separate files.

Criteria, applied to 3-hour running means of V and |B| to suppress single-hour noise:
  1. dB/dt > 0.6 nT/h at t0
  2. V(t0) <= 450 km/s
  3. V(t0 + 24 h) - V(t0) > 30 km/s
  4. max V in [t0, t0 + 72 h] >= 500 km/s
Candidates less than 3 days apart are merged, keeping the one with the lowest V(t0).
A stream ends at the first hour after its speed maximum (within 72 h of onset) when V < 450 km/s.
A candidate that starts before the previous stream has ended is part of that stream.
"""
import pandas as pd, numpy as np

D = "data/"
YEARS = {"B": 2023, "A": 2025, "C": 2026}
WIN = {"B": ("2023-09-01", "2023-11-30"), "A": ("2025-09-01", "2025-11-30"), "C": ("2026-09-01", "2026-11-15")}


def find_streams(o):
    V = o.flow_speed_kms.rolling(3, center=True, min_periods=2).mean()
    B = o.b_mag_nT.rolling(3, center=True, min_periods=2).mean()
    dB = B.diff()                                   # nT per hour (hourly cadence)
    cand = []
    for t in o.index[(dB > 0.6) & (V <= 450)]:
        v0 = V.loc[t]
        v24 = V.get(t + pd.Timedelta(hours=24), np.nan)
        vmax3 = V.loc[t:t + pd.Timedelta(hours=72)].max()
        if np.isfinite(v24) and v24 - v0 > 30 and vmax3 >= 500:
            cand.append((t, v0))
    # merge candidates closer than 3 days, keeping the lowest-speed onset
    merged = []
    for t, v0 in cand:
        if merged and t - merged[-1][0] < pd.Timedelta(days=3):
            if v0 < merged[-1][1]:
                merged[-1] = (t, v0)
        else:
            merged.append((t, v0))
    rows, last_end = [], None
    for t, v0 in merged:
        if last_end is not None and t < last_end:
            continue
        seg = V.loc[t:]
        tmax = seg.loc[:t + pd.Timedelta(hours=72)].idxmax()   # peak of this stream's rise
        after = seg.loc[tmax:]
        below = after[after < 450]
        tend = below.index[0] if len(below) else after.index[-1]
        tpk = V.loc[t:tend].idxmax()                            # highest speed over the whole stream
        rows.append(dict(onset_utc=t, v_onset=round(v0, 1), peak_time_utc=tpk,
                         peak_speed=round(float(V.loc[tpk]), 1), end_utc=tend,
                         duration_days=round((tend - t).total_seconds() / 86400, 2)))
        last_end = tend
    return pd.DataFrame(rows)


allrows, summary = [], {}
for k, yr in YEARS.items():
    o = pd.read_csv(D + f"omni_search_{yr}.csv", parse_dates=["time_utc"]).set_index("time_utc")
    o = o.asfreq("1h")
    s = find_streams(o)
    s.insert(0, "window", k)
    t0, t1 = pd.Timestamp(WIN[k][0], tz=o.index.tz), pd.Timestamp(WIN[k][1], tz=o.index.tz) + pd.Timedelta(days=1)
    s["onset_in_window"] = (s.onset_utc >= t0) & (s.onset_utc < t1)
    # time-in-stream over the part of the window where |B| exists (2026 field data end 29 Oct)
    have = o.loc[t0:t1 - pd.Timedelta(hours=1), "b_mag_nT"].notna()
    last = have[have].index.max()
    hours = pd.Series(False, index=o.loc[t0:last].index)
    for _, r in s.iterrows():
        hours.loc[max(r.onset_utc, t0):min(r.end_utc, last)] = True
    w = s[s.onset_in_window]
    summary[k] = dict(year=yr, streams_in_window=len(w), mean_duration_days=round(w.duration_days.mean(), 1),
                      mean_peak_speed=round(w.peak_speed.mean(), 0), pct_time_in_stream=round(100 * hours.mean(), 0),
                      search_ends=str(last))
    allrows.append(s)
pd.concat(allrows).to_csv("work/streams.csv", index=False)
print(pd.DataFrame(summary).T.loc[["B", "A", "C"]].to_string())
