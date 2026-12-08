"""Sanity checks on the nine CSV files: row counts, cadence, ranges, event lists.
Run from this folder: python check_data.py"""
import pandas as pd, numpy as np, sys
D="data/"
pd.set_option("display.width",250); pd.set_option("display.max_columns",30)
om={k:pd.read_csv(D+f"omni_{k}.csv",parse_dates=["time_utc"]) for k in "ABC"}
go={k:pd.read_csv(D+f"goes_e2_{k}.csv",parse_dates=["time_utc"]) for k in "ABC"}
al=pd.read_csv(D+"alerts.csv"); pe=pd.read_csv(D+"proton_events.csv"); st=pd.read_csv(D+"storms.csv")
print(pe.drop(columns=["source","source_files"]).to_string()); print(st.drop(columns=["kp_values_8x3h","kp_status"]).to_string())
for k in "ABC":
    o=om[k]; g=go[k]
    print(f"\n===== {k} OMNI rows {len(o)} dt unique {o.time_utc.diff().dropna().unique()} dup {o.time_utc.duplicated().sum()}")
    print(o[["bz_gsm_nT","proton_density_cm3","flow_speed_kms","flow_pressure_nPa","kp_x10","sunspot_R","dst_nT","ae_nT","f107_sfu"]].describe().loc[["count","min","50%","mean","max"]].round(1).to_string())
    i=o.dst_nT.idxmin(); print("min Dst at",o.time_utc[i],o.dst_nT[i]," max Kp10",o.kp_x10.max(),"at",o.time_utc[o.kp_x10.idxmax()], "max V", o.flow_speed_kms.max(), o.time_utc[o.flow_speed_kms.idxmax()])
    print("sc ids",o.imf_sc_id.value_counts(dropna=False).to_dict(),o.plasma_sc_id.value_counts(dropna=False).to_dict())
    print(f"GOES rows {len(g)} dt {g.time_utc.diff().dropna().unique()} qf {g.quality_flag.value_counts().to_dict()} yaw {g.yaw_flip_flag.value_counts(dropna=False).to_dict()}")
    print(g[["flux_pfu","flux_etel1","flux_etel2","flux_etel3","flux_etel4","flux_etel5"]].describe().loc[["count","min","50%","mean","max"]].round(1).to_string())
    print("flux_pfu==etel4:",np.allclose(g.flux_pfu.fillna(-1),g.flux_etel4.fillna(-1)), " neg:",(g.flux_pfu<0).sum())
print(al.groupby(["window","alert_type"]).size())
print(al[["window","issue_time_utc","alert_type","threshold_reached_or_begin_utc","satellite","yesterday_max_flux_pfu"]].head(12).to_string())
