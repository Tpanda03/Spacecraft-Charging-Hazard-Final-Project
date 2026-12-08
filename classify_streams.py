"""Classify each stream in work/streams.csv by CME involvement using DONKI records.
Writes work/streams_classified.csv. Run after identify_streams.py.
Run from the repository root: python classify_streams.py

Input: data/donki_ips_<year>.json for 2023, 2025, 2026 (20 July to 5 December).
  DONKI interplanetary-shock (IPS) records at Earth, from
  https://kauai.ccmc.gsfc.nasa.gov/DONKI/WS/get/IPS?startDate=YYYY-07-20&endDate=YYYY-12-05&location=Earth
  If a file is missing the script tries to download it (needs internet access).

A "CME arrival" is a DONKI IPS at Earth whose linkedEvents include a CME. Shocks with no
linked CME (for example stream-interaction shocks) are not counted.

Rule, with t0 = stream onset, tpk = time of peak speed, tend = stream end:
  CME-dominated : a CME arrival within 12 h of t0 or within 12 h of tpk
  Stream + CME  : otherwise, a CME arrival between t0 - 1 day and tend
  Clean         : no CME arrival between t0 - 1 day and tend
"""
import json
import os
import urllib.request

import pandas as pd

from common import DATA, ORDER, WORK, YEARS

URL = "https://kauai.ccmc.gsfc.nasa.gov/DONKI/WS/get/IPS?startDate={y}-07-20&endDate={y}-12-05&location=Earth"


def load_ips(year):
    path = DATA + f"donki_ips_{year}.json"
    if not os.path.exists(path):
        with urllib.request.urlopen(URL.format(y=year), timeout=60) as r, open(path, "wb") as f:
            f.write(r.read())
    with open(path) as fh:
        records = json.load(fh)
    rows = []
    for e in records:
        linked = [x.get("activityID", "") for x in (e.get("linkedEvents") or [])]
        t = pd.Timestamp(e["eventTime"])
        t = t.tz_convert("UTC") if t.tzinfo else t.tz_localize("UTC")
        rows.append(dict(time=t, cme_linked=any("CME" in a for a in linked), activity=e.get("activityID", "")))
    return pd.DataFrame(rows)


def classify(row, arrivals):
    t0, tpk, tend = row.onset_utc, row.peak_time_utc, row.end_utc
    h12 = pd.Timedelta(hours=12)
    near = arrivals[((arrivals - t0).abs() <= h12) | ((arrivals - tpk).abs() <= h12)]
    if len(near):
        return "CME-dominated", "; ".join(str(x) for x in near)
    inside = arrivals[(arrivals >= t0 - pd.Timedelta(days=1)) & (arrivals <= tend)]
    if len(inside):
        return "stream + CME", "; ".join(str(x) for x in inside)
    return "clean", ""


s = pd.read_csv(WORK + "streams.csv", parse_dates=["onset_utc", "peak_time_utc", "end_utc"])
for c in ("onset_utc", "peak_time_utc", "end_utc"):
    s[c] = pd.to_datetime(s[c], utc=True)
out = []
for k in ORDER:
    ips = load_ips(YEARS[k])
    arr = pd.Series(sorted(ips.loc[ips.cme_linked, "time"]))
    w = s[s.window == k].copy()
    res = w.apply(lambda r: classify(r, arr), axis=1, result_type="expand")
    w["category"], w["cme_arrivals"] = res[0], res[1]
    out.append(w)
s = pd.concat(out)
s.to_csv(WORK + "streams_classified.csv", index=False)
inw = s[s.onset_in_window]
print(inw.groupby(["window", "category"]).size().unstack(fill_value=0).reindex(list(ORDER)).to_string())
