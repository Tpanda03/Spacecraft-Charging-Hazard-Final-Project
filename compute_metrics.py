"""Summary metrics for each study window: solar-wind speed, storm hours, >2 MeV exceedance
days and episodes (Table 1), fluence, and the O'Brien-McPherron Dst model.

Reads data/omni_<k>.csv, data/goes_e2_<k>.csv and the proton event list. Writes
work/metrics.json, plus work/o_<k>.pkl (hourly OMNI with modeled Dst) and work/g_<k>.pkl
(5-minute GOES flux with the proton-event mask) for make_figures.py and event_aligned_test.py.

Run from the repository root: python compute_metrics.py
"""
import json
import os

import numpy as np
import pandas as pd

from common import ALERT_PFU, DATA, ORDER, WORK, proton_events

GOES19_SCALE = 0.72  # NOAA median GOES-16/GOES-19 ratio, telescope 4 (sensitivity check only)


def obrien_mcpherron(V, Bz, dst_star0):
    """Pressure-corrected Dst* from O'Brien & McPherron (2000), forward Euler with a 1 h step.
    V in km/s, Bz in nT (GSM). The state is held through gaps in the solar-wind data."""
    vbs = V * np.clip(-Bz, 0, None) * 1e-3  # mV/m
    out = np.empty(len(V))
    x = dst_star0
    for i, e in enumerate(vbs):
        if np.isnan(e):
            out[i] = np.nan
            continue
        q = -4.4 * (e - 0.49) if e > 0.49 else 0.0  # nT/h
        tau = 2.40 * np.exp(9.74 / (4.69 + e))       # h
        x = x + (q - x / tau)
        out[i] = x
    return out


def run_lengths(flags):
    """Lengths of consecutive runs of True."""
    runs, n = [], 0
    for f in flags:
        if f:
            n += 1
        elif n:
            runs.append(n)
            n = 0
    if n:
        runs.append(n)
    return runs


def per30(count, ndays):
    return round(count / ndays * 30, 1)


def window_metrics(k, o, g, pe, alerts):
    r = {}
    ndays = (o.index[-1] - o.index[0]).total_seconds() / 86400 + 1 / 24
    r["days"] = round(ndays, 1)

    # solar wind and geomagnetic activity
    v = o.flow_speed_kms.dropna()
    r["V_valid_h"] = len(v)
    r["V_mean"] = round(v.mean(), 1)
    r["V_median"] = v.median()
    r["V_gt500_pct"] = round(100 * (v > 500).mean(), 1)
    r["V_gt600_pct"] = round(100 * (v > 600).mean(), 1)
    r["Kp_ge5minus_h_per30d"] = per30((o.kp_x10 >= 47).sum(), ndays)
    r["Kp_ge7minus_h_per30d"] = per30((o.kp_x10 >= 67).sum(), ndays)
    r["Dst_lt_m50_h_per30d"] = per30((o.dst_nT < -50).sum(), ndays)
    r["Dst_lt_m100_h_per30d"] = per30((o.dst_nT < -100).sum(), ndays)
    r["Dst_min"] = int(o.dst_nT.min())
    r["R_mean"] = round(o.sunspot_R.mean(), 1)
    r["F107_mean"] = round(o.f107_sfu.mean(), 1)
    bz = o.bz_gsm_nT.dropna()
    r["Bz_lt_m10_h_per30d"] = round((bz < -10).sum() / len(bz) * 24 * 30, 1)

    # recurrence: autocorrelation of hourly speed (the 2026 record ends early, so drop the gap)
    vv = o.flow_speed_kms.interpolate(limit=6)
    if k == "C":
        vv = vv.dropna()
    r["V_autocorr"] = {str(d): round(vv.autocorr(lag=24 * d), 2) for d in (7, 14, 20, 27)}

    # electron flux, with samples inside proton events masked
    g["sep"] = False
    for _, e in pe[pe.window == k].iterrows():
        g.loc[pd.Timestamp(e.start_utc):pd.Timestamp(e.end_utc), "sep"] = True
    r["sep_masked_5min"] = int(g.sep.sum())
    f = g.flux_pfu.where(~g.sep)
    r["goes_valid_pct"] = round(100 * f.notna().mean(), 1)

    daily = f.resample("1D").agg(["max", "count", "mean"])
    daily_unmasked = g.flux_pfu.resample("1D").max()
    exceed = daily["max"] >= ALERT_PFU
    r["days_ge1000"] = int(exceed.sum())
    r["days_ge1000_per30d"] = per30(r["days_ge1000"], ndays)
    r["days_ge1000_nomask"] = int((daily_unmasked >= ALERT_PFU).sum())
    r["pct_5min_ge1000"] = round(100 * (f >= ALERT_PFU).sum() / f.notna().sum(), 1)
    r["pct_5min_ge1000_fill_as_below"] = round(100 * (f >= ALERT_PFU).sum() / len(f), 1)
    r["peak_flux_masked"] = round(f.max())
    r["peak_time"] = str(f.idxmax())
    r["median_flux"] = round(f.median(), 1)
    r["days_half_valid"] = int((daily["count"] >= 144).sum())  # at least 144 of 288 samples
    runs = run_lengths(exceed.values)
    r["episodes"] = len(runs)
    r["longest_episode_days"] = max(runs) if runs else 0

    if k != "B":  # GOES-19 windows
        fs = f * GOES19_SCALE
        r["scaled072_pct_5min_ge1000"] = round(100 * (fs >= ALERT_PFU).sum() / fs.notna().sum(), 1)
        r["scaled072_days_ge1000"] = int((fs.resample("1D").max() >= ALERT_PFU).sum())

    # fluence per day (electrons cm^-2 sr^-1): fill counted as zero (lower bound), and
    # fill interpolated in time
    lo = (f.fillna(0) * 300).sum()
    hi = (f.interpolate(limit_direction="both").where(~g.sep).fillna(0) * 300).sum()
    r["fluence_per_day_lo"] = float(f"{lo / ndays:.3g}")
    r["fluence_per_day_interp"] = float(f"{hi / ndays:.3g}")

    # cross-check against SWPC alerts: days with an ALERT, or that a continuation calls "yesterday"
    if alerts is None:
        r["alert_days"] = None
    else:
        a = alerts[alerts.window == k]
        alert_days = set(pd.to_datetime(a[a.alert_type == "ALERT"].threshold_reached_or_begin_utc).dt.date)
        cont = a[a.alert_type == "CONTINUED ALERT"]
        alert_days |= set((pd.to_datetime(cont.issue_time_utc).dt.floor("1D") - pd.Timedelta(days=1)).dt.date)
        alert_days = {x for x in alert_days if o.index[0].date() <= x <= o.index[-1].date()}
        goes_days = set(daily_unmasked[daily_unmasked >= ALERT_PFU].index.date)
        r["alert_days"] = len(alert_days)
        r["goes_days_not_in_alerts"] = sorted(str(x) for x in goes_days - alert_days)
        r["alert_days_not_in_goes"] = sorted(str(x) for x in alert_days - goes_days)

    # daily mean speed against log10 daily mean flux, flux lagged 0-5 days
    dv = o.flow_speed_kms.resample("1D").mean()
    dlogf = np.log10(daily["mean"].where(daily["count"] >= 144))
    r["lagcorr_V_logflux"] = {str(L): round(dv.corr(dlogf.shift(-L)), 2) for L in range(6)}

    # Dst model, started from the pressure-corrected observed Dst at the first hour
    P = o.flow_pressure_nPa
    dst_star0 = o.dst_nT.iloc[0] - 7.26 * np.sqrt(P.dropna().iloc[0]) + 11
    dst_star = obrien_mcpherron(o.flow_speed_kms.values, o.bz_gsm_nT.values, dst_star0)
    o["dst_model"] = dst_star + 7.26 * np.sqrt(P.values) - 11
    ok = o.dst_model.notna()
    err = (o.dst_model - o.dst_nT)[ok]
    r["dstmodel_r"] = round(np.corrcoef(o.dst_model[ok], o.dst_nT[ok])[0, 1], 2)
    r["dstmodel_rmse"] = round(float(np.sqrt((err ** 2).mean())), 1)
    r["dstmodel_min"] = round(float(o.dst_model.min()))
    return r


def overlap_ratio():
    """GOES-16/GOES-19 flux ratio per telescope over the December 2024 overlap (both > 100 pfu)."""
    a = pd.read_csv(DATA + "goes_overlap_g16.csv", parse_dates=["time_utc"]).set_index("time_utc")
    b = pd.read_csv(DATA + "goes_overlap_g19.csv", parse_dates=["time_utc"]).set_index("time_utc")
    ratios = {}
    for t in [f"flux_etel{i}" for i in range(1, 6)]:
        j = pd.concat([a[t], b[t]], axis=1, keys=["g16", "g19"]).dropna()
        j = j[(j.g16 > 100) & (j.g19 > 100)]
        q = j.g16 / j.g19
        ratios[t] = dict(n=int(len(j)), median=round(float(q.median()), 3),
                         q25=round(float(q.quantile(.25)), 3), q75=round(float(q.quantile(.75)), 3))
    return ratios


pe = proton_events()
alerts = pd.read_csv(DATA + "alerts.csv") if os.path.exists(DATA + "alerts.csv") else None
omni, goes, res = {}, {}, {}
for k in ORDER:
    omni[k] = pd.read_csv(DATA + f"omni_{k}.csv", parse_dates=["time_utc"]).set_index("time_utc")
    goes[k] = pd.read_csv(DATA + f"goes_e2_{k}.csv", parse_dates=["time_utc"]).set_index("time_utc")
    res[k] = window_metrics(k, omni[k], goes[k], pe, alerts)
    omni[k].to_pickle(WORK + f"o_{k}.pkl")
    goes[k].to_pickle(WORK + f"g_{k}.pkl")
print(pd.DataFrame(res)[list(ORDER)].to_string())

# November 2025 storm detail
o = omni["A"]
cols = ["bz_gsm_nT", "flow_speed_kms", "flow_pressure_nPa", "dst_nT", "dst_model", "kp_x10"]
print(o.loc["2025-11-11 18:00":"2025-11-13 12:00", cols].iloc[::3].round(1).to_string())
print(goes["A"].loc["2025-11-10":"2025-11-14", "flux_pfu"].resample("12h").agg(["median", "max"]).round(0).to_string())

if os.path.exists(DATA + "goes_overlap_g16.csv"):
    res["overlap_g16_over_g19"] = overlap_ratio()
    print("GOES-16/GOES-19 ratio, Dec 2024 overlap (both > 100 pfu):", res["overlap_g16_over_g19"])

with open(WORK + "metrics.json", "w") as fh:
    json.dump(res, fh, indent=1, default=str)
