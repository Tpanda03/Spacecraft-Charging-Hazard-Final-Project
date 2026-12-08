"""Convert the NCEI GOES-R netCDF files (step_2_data) to the GOES CSVs read by compute_metrics.py.

Usage (from the repository root): python prepare_goes.py <folder with the downloaded netCDF files>

The folder is expected to hold one subfolder per data set, as downloaded from NCEI:
  Window B (2023)/, Window A (2025)/, Window C (2026)/          MPS-HI L2 electron files
  Proton data/2023 Window/, 2025 Window/, 2026 Window/           SGPS L2 proton files
  Calibration overlap/g16/, Calibration overlap/g19/            MPS-HI, December 2024

Writes data/goes_e2_A.csv (2025), goes_e2_B.csv (2023), goes_e2_C.csv (2026):
  MPS-HI L2 5-min >2 MeV integral electron flux (E11) for all five telescopes; flux_pfu is
  telescope 4. Also yaw_flip_flag and quality_flag (count of 1-s samples flagged bad in E11, T4).
Writes data/proton_events_sgps.csv:
  >10 MeV proton events at the SWPC S1 level (>= 10 pfu) found in the SGPS L2 5-min data, for
  use when the SWPC event list (data/proton_events.csv) is not available. The >10 MeV integral is
  approximated as the sum of SGPS differential channels (flux x width) above 10 MeV plus the
  >500 MeV channel, averaged over the two sensor units, so times can differ from SWPC's list.
Writes data/goes_overlap_g16.csv and goes_overlap_g19.csv (December 2024 overlap period).
"""
import glob
import os
import sys
import warnings

import netCDF4 as nc
import numpy as np
import pandas as pd

ROOT = sys.argv[1]
EPOCH = pd.Timestamp("2000-01-01 12:00:00", tz="UTC")
WIN = {"B": ("Window B (2023)", "Proton data/2023 Window", "2023-09-01", "2023-11-30"),
       "A": ("Window A (2025)", "Proton data/2025 Window", "2025-09-01", "2025-11-30"),
       "C": ("Window C (2026)", "Proton data/2026 Window", "2026-09-01", "2026-11-15")}


def times(d):
    return EPOCH + pd.to_timedelta(np.asarray(d.variables["time"][:], float), unit="s")


def electrons(files):
    parts = []
    for f in sorted(files):
        with nc.Dataset(f) as d:
            a = np.ma.filled(d.variables["AvgIntElectronFlux"][:].astype(float), np.nan)
            df = pd.DataFrame({f"flux_etel{i+1}": a[:, i] for i in range(5)}, index=times(d))
            df["quality_flag"] = np.ma.filled(d.variables["IntDQFerrSum"][:, 3].astype(float), np.nan)
            df["yaw_flip_flag"] = np.ma.filled(d.variables["yaw_flip_flag"][:].astype(float), np.nan)
            parts.append(df)
    df = pd.concat(parts).sort_index()
    df = df[~df.index.duplicated()]
    df.insert(0, "flux_pfu", df["flux_etel4"])
    df.index.name = "time_utc"
    return df


def protons(files):
    """Approximate >10 MeV integral proton flux (pfu), averaged over the two SGPS units."""
    parts = []
    for f in sorted(files):
        with nc.Dataset(f) as d:
            diff = np.ma.filled(d.variables["AvgDiffProtonFlux"][:].astype(float), np.nan)
            lo = np.asarray(d.variables["DiffProtonLowerEnergy"][:], float)
            hi = np.asarray(d.variables["DiffProtonUpperEnergy"][:], float)
            integ = np.ma.filled(d.variables["AvgIntProtonFlux"][:].astype(float), np.nan)
            out = np.full(diff.shape[:2], np.nan)
            for u in range(diff.shape[1]):
                width = np.clip(hi[u] - np.maximum(lo[u], 10000.0), 0, None)  # keV above 10 MeV
                ok = ~np.all(np.isnan(diff[:, u, :]), axis=1)
                out[ok, u] = np.nansum(diff[ok, u, :] * width, axis=1) + np.nan_to_num(integ[ok, u])
            with warnings.catch_warnings():  # samples where both units are fill give NaN
                warnings.simplefilter("ignore", RuntimeWarning)
                parts.append(pd.Series(np.nanmean(out, axis=1), index=times(d)))
    s = pd.concat(parts).sort_index()
    return s[~s.index.duplicated()]


def events(p10, k):
    on = (p10 >= 10).fillna(False).astype(int)
    edges = on.diff().fillna(on.iloc[0])
    starts, ends = list(p10.index[edges == 1]), list(p10.index[edges == -1])
    if len(ends) < len(starts):
        ends.append(p10.index[-1])
    rows = []
    for a, b in zip(starts, ends):
        seg = p10.loc[a:b]
        rows.append(dict(window=k, threshold="S1 >10 MeV >=10 pfu (SGPS-derived)", start_utc=a,
                         max_utc=seg.idxmax(), end_utc=b, max_pfu=round(float(seg.max()), 1)))
    return rows


os.makedirs("data", exist_ok=True)
ev = []
for k, (e_dir, p_dir, t0, t1) in WIN.items():
    sl = slice(pd.Timestamp(t0, tz="UTC"), pd.Timestamp(t1, tz="UTC") + pd.Timedelta(hours=23, minutes=55))
    e = electrons(glob.glob(os.path.join(ROOT, e_dir, "*.nc"))).loc[sl]
    e.to_csv(f"data/goes_e2_{k}.csv")
    p = protons(glob.glob(os.path.join(ROOT, p_dir, "*.nc"))).loc[sl]
    new = events(p, k)
    ev += new
    print(f"{k}: {len(e)} samples, {e.flux_pfu.isna().sum()} fill on telescope 4, {len(new)} proton events")
pd.DataFrame(ev).to_csv("data/proton_events_sgps.csv", index=False)
for sat in ("g16", "g19"):
    electrons(glob.glob(os.path.join(ROOT, "Calibration overlap", sat, "*.nc"))).to_csv(f"data/goes_overlap_{sat}.csv")
print(pd.DataFrame(ev).to_string())
