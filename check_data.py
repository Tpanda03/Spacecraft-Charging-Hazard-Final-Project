"""Sanity checks on the input CSVs: row counts, time step, value ranges and the event lists.
Used to confirm the files are complete and that known storms appear at the right times
(minimum Dst of -217 nT on 12 Nov 2025 and -163 nT on 5 Nov 2023).

Run from the repository root: python check_data.py
"""
import os

import numpy as np
import pandas as pd

from common import DATA, ORDER

pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)

OMNI_COLS = ["bz_gsm_nT", "proton_density_cm3", "flow_speed_kms", "flow_pressure_nPa", "kp_x10",
             "sunspot_R", "dst_nT", "ae_nT", "f107_sfu"]
GOES_COLS = ["flux_pfu"] + [f"flux_etel{i}" for i in range(1, 6)]
STATS = ["count", "min", "50%", "mean", "max"]


def read_optional(name):
    path = DATA + name
    return pd.read_csv(path) if os.path.exists(path) else None


pe = read_optional("proton_events.csv")
storms = read_optional("storms.csv")
alerts = read_optional("alerts.csv")
if pe is not None:
    print(pe.drop(columns=["source", "source_files"], errors="ignore").to_string())
if storms is not None:
    print(storms.drop(columns=["kp_values_8x3h", "kp_status"], errors="ignore").to_string())

for k in ORDER:
    o = pd.read_csv(DATA + f"omni_{k}.csv", parse_dates=["time_utc"])
    g = pd.read_csv(DATA + f"goes_e2_{k}.csv", parse_dates=["time_utc"])

    steps = o.time_utc.diff().dropna().unique()
    print(f"\n===== {k} OMNI rows {len(o)} dt unique {steps} dup {o.time_utc.duplicated().sum()}")
    print(o[[c for c in OMNI_COLS if c in o]].describe().loc[STATS].round(1).to_string())
    i_dst, i_kp, i_v = o.dst_nT.idxmin(), o.kp_x10.idxmax(), o.flow_speed_kms.idxmax()
    print("min Dst at", o.time_utc[i_dst], o.dst_nT[i_dst],
          " max Kp10", o.kp_x10.max(), "at", o.time_utc[i_kp],
          "max V", o.flow_speed_kms.max(), o.time_utc[i_v])
    if "imf_sc_id" in o:
        print("sc ids", o.imf_sc_id.value_counts(dropna=False).to_dict(),
              o.plasma_sc_id.value_counts(dropna=False).to_dict())

    print(f"GOES rows {len(g)} dt {g.time_utc.diff().dropna().unique()} "
          f"qf {g.quality_flag.value_counts().to_dict()} yaw {g.yaw_flip_flag.value_counts(dropna=False).to_dict()}")
    print(g[GOES_COLS].describe().loc[STATS].round(1).to_string())
    same = np.allclose(g.flux_pfu.fillna(-1), g.flux_etel4.fillna(-1))
    print("flux_pfu==etel4:", same, " neg:", (g.flux_pfu < 0).sum())

if alerts is not None:
    print(alerts.groupby(["window", "alert_type"]).size())
    cols = ["window", "issue_time_utc", "alert_type", "threshold_reached_or_begin_utc", "satellite",
            "yesterday_max_flux_pfu"]
    print(alerts[cols].head(12).to_string())
