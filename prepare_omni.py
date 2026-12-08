"""Convert CDAWeb OMNI hourly netCDF files (omni2_h0s_mrg1hr_*.nc) to the CSVs read by
identify_streams.py (data/omni_search_<year>.csv, 20 Jul - 5 Dec) and the window files read by
compute_metrics.py (data/omni_A.csv 2025, omni_B.csv 2023, omni_C.csv 2026). Sunspot number and
F10.7 are not in these downloads, so those columns are left blank.

Usage (from this folder): python prepare_omni.py <folder with the omni2_h0s_mrg1hr_*.nc files>

Fill values (999.9 for B, 9999 for V, 99.99 for pressure, 99 for Kp, 99999 for Dst) become blank.
Time is the start of each hour (CDF Epoch).
"""
import sys, glob, os
import numpy as np, pandas as pd, netCDF4 as nc

CDF_EPOCH_TO_UNIX_MS = 62167219200000.0
COLS = {"V": ("flow_speed_kms", 9999.0), "ABS_B": ("b_mag_nT", 999.9), "BZ_GSM": ("bz_gsm_nT", 999.9),
        "Pressure": ("flow_pressure_nPa", 99.99), "N": ("proton_density_cm3", 999.9),
        "KP": ("kp_x10", 99), "DST": ("dst_nT", 99999)}

os.makedirs("data", exist_ok=True)
for f in sorted(glob.glob(os.path.join(sys.argv[1], "*omni2_h0s_mrg1hr_*.nc"))):
    with nc.Dataset(f) as d:
        ms = np.asarray(d.variables["Epoch"][:], float) - CDF_EPOCH_TO_UNIX_MS
        t = pd.to_datetime(ms, unit="ms", utc=True).round("1h")
        df = pd.DataFrame(index=pd.Index(t, name="time_utc"))
        for var, (name, fill) in COLS.items():
            a = np.ma.filled(d.variables[var][:].astype(float), np.nan)
            a[a >= fill * 0.999] = np.nan
            df[name] = a
    yr = df.index[len(df) // 2].year
    df.to_csv(f"data/omni_search_{yr}.csv")
    k, (t0, t1) = {2023: ("B", ("2023-09-01", "2023-11-30")), 2025: ("A", ("2025-09-01", "2025-11-30")),
                   2026: ("C", ("2026-09-01", "2026-11-15"))}[yr]
    w = df.loc[t0:t1 + " 23:00"].copy()
    w["sunspot_R"] = np.nan; w["f107_sfu"] = np.nan
    w.to_csv(f"data/omni_{k}.csv")
    last_b = df.b_mag_nT.last_valid_index(); last_v = df.flow_speed_kms.last_valid_index()
    print(f"{yr}: {df.index[0]} to {df.index[-1]}, {len(df)} h; |B| ends {last_b}, V ends {last_v}")
