"""Window metrics for A (2025), B (2023), C (2026): speed, storm hours, electron
exceedance days, fluence, lag correlation, and the O'Brien-McPherron Dst model.
Writes intermediate tables to work/. Run before make_figures.py.
Run from this folder: python compute_metrics.py"""
import pandas as pd, numpy as np, json, os
D="data/"; W="ABC"
LBL={"B":"B: Sep-Nov 2023 (pre-max)","A":"A: Sep-Nov 2025 (post-max)","C":"C: Sep 1-Nov 15 2026"}
om={k:pd.read_csv(D+f"omni_{k}.csv",parse_dates=["time_utc"]).set_index("time_utc") for k in W}
go={k:pd.read_csv(D+f"goes_e2_{k}.csv",parse_dates=["time_utc"]).set_index("time_utc") for k in W}
# SWPC proton event list if present, otherwise the SGPS-derived list from prepare_goes.py
PE_FILE=D+"proton_events.csv" if os.path.exists(D+"proton_events.csv") else D+"proton_events_sgps.csv"
print("proton events from",PE_FILE)
pe=pd.read_csv(PE_FILE); pe=pe[pe.threshold.str.contains("S1")]
al=pd.read_csv(D+"alerts.csv") if os.path.exists(D+"alerts.csv") else None
res={}
def obm(V,Bz,P,dst0):
    VBs=(V*np.clip(-Bz,0,None)*1e-3); out=np.empty(len(V)); x=dst0
    for i in range(len(V)):
        if np.isnan(VBs[i]): out[i]=np.nan; continue   # hold state through gaps
        Q=-4.4*(VBs[i]-0.49) if VBs[i]>0.49 else 0.0; tau=2.40*np.exp(9.74/(4.69+VBs[i]))
        x=x+(Q-x/tau); out[i]=x
    return out
for k in W:
    o=om[k]; g=go[k].copy(); r={}
    ndays=(o.index[-1]-o.index[0]).total_seconds()/86400+1/24; r["days"]=round(ndays,1)
    v=o.flow_speed_kms.dropna()
    r["V_valid_h"]=len(v); r["V_mean"]=round(v.mean(),1); r["V_median"]=v.median()
    r["V_gt500_pct"]=round(100*(v>500).mean(),1); r["V_gt600_pct"]=round(100*(v>600).mean(),1)
    r["Kp_ge5minus_h_per30d"]=round((o.kp_x10>=47).sum()/ndays*30,1)
    r["Kp_ge7minus_h_per30d"]=round((o.kp_x10>=67).sum()/ndays*30,1)
    r["Dst_lt_m50_h_per30d"]=round((o.dst_nT<-50).sum()/ndays*30,1)
    r["Dst_lt_m100_h_per30d"]=round((o.dst_nT<-100).sum()/ndays*30,1)
    r["Dst_min"]=int(o.dst_nT.min()); r["R_mean"]=round(o.sunspot_R.mean(),1); r["F107_mean"]=round(o.f107_sfu.mean(),1)
    bz=o.bz_gsm_nT.dropna(); r["Bz_lt_m10_h_per30d"]=round((bz<-10).sum()/len(bz)*24*30,1)
    # 27-day autocorrelation of hourly V
    vv=o.flow_speed_kms.interpolate(limit=6); 
    r["V_autocorr"]={str(d):round(vv.autocorr(lag=24*d),2) for d in (7,14,20,27)} if k!="C" else {str(d):round(vv.dropna().autocorr(lag=24*d),2) for d in (7,14,20,27)}
    # GOES: mask proton events
    g["sep"]=False
    for _,e in pe[pe.window==k].iterrows(): g.loc[pd.Timestamp(e.start_utc):pd.Timestamp(e.end_utc),"sep"]=True
    r["sep_masked_5min"]=int(g.sep.sum())
    f=g.flux_pfu.where(~g.sep)
    r["goes_valid_pct"]=round(100*f.notna().mean(),1)
    d=f.resample("1D").agg(["max","count","mean"]); dall=g.flux_pfu.resample("1D").max()
    r["days_ge1000"]=int((d["max"]>=1000).sum()); r["days_ge1000_per30d"]=round(r["days_ge1000"]/ndays*30,1)
    r["days_ge1000_nomask"]=int((dall>=1000).sum())
    r["pct_5min_ge1000"]=round(100*(f>=1000).sum()/f.notna().sum(),1)
    r["peak_flux_masked"]=round(f.max()); r["median_flux"]=round(f.median(),1)
    # added for the report: Table 1 columns that were not computed before
    r["peak_time"]=str(f.idxmax())
    r["pct_5min_ge1000_fill_as_below"]=round(100*(f>=1000).sum()/len(f),1)   # 2023 basis in the report (9.5%)
    r["days_half_valid"]=int((d["count"]>=144).sum())                       # "days with >=50% data"
    exc=(d["max"]>=1000).astype(int).values; runs=[len(x) for x in "".join(map(str,exc)).split("0") if x]
    r["episodes"]=len(runs); r["longest_episode_days"]=max(runs) if runs else 0
    if k!="B":   # GOES-19 windows: sensitivity to the NOAA GOES-16/GOES-19 ratio of 0.72
        fs=f*0.72; r["scaled072_pct_5min_ge1000"]=round(100*(fs>=1000).sum()/fs.notna().sum(),1)
        r["scaled072_days_ge1000"]=int((fs.resample("1D").max()>=1000).sum())
    # fluence (e/cm2/sr): lower bound fills=0 ; upper: time-interpolated
    lo=(f.fillna(0)*300).sum(); fi=f.where(g.sep, f.interpolate(limit_direction="both")) ; hi=(fi.where(~g.sep).fillna(0)*300).sum()
    r["fluence_per_day_lo"]=float(f"{lo/ndays:.3g}"); r["fluence_per_day_interp"]=float(f"{hi/ndays:.3g}")
    # alert-days cross-check: days on which an ALERT threshold was reached or a continuation says yesterday exceeded
    if al is None: r["alert_days"]=None
    else:
     a=al[al.window==k]; ad=set(pd.to_datetime(a[a.alert_type=="ALERT"].threshold_reached_or_begin_utc).dt.date)
     c=a[a.alert_type=="CONTINUED ALERT"]; ad|=set((pd.to_datetime(c.issue_time_utc).dt.floor("1D")-pd.Timedelta(days=1)).dt.date)
     ad={x for x in ad if o.index[0].date()<=x<=o.index[-1].date()}
     gd=set(dall[dall>=1000].index.date); r["alert_days"]=len(ad); r["goes_days_not_in_alerts"]=sorted(str(x) for x in gd-ad); r["alert_days_not_in_goes"]=sorted(str(x) for x in ad-gd)
    # lag correlation: daily mean V vs log10 daily mean flux
    dv=o.flow_speed_kms.resample("1D").mean(); df=np.log10(d["mean"].where(d["count"]>=144))
    r["lagcorr_V_logflux"]={str(L):round(dv.corr(df.shift(-L)),2) for L in range(0,6)}
    # Dst model
    P=o.flow_pressure_nPa; dst_star0=o.dst_nT.iloc[0]-7.26*np.sqrt(P.dropna().iloc[0])+11
    ds=obm(o.flow_speed_kms.values,o.bz_gsm_nT.values,P.values,dst_star0); o["dst_model"]=ds+7.26*np.sqrt(P.values)-11
    ok=o.dst_model.notna(); r["dstmodel_r"]=round(np.corrcoef(o.dst_model[ok],o.dst_nT[ok])[0,1],2); r["dstmodel_rmse"]=round(float(np.sqrt(((o.dst_model-o.dst_nT)[ok]**2).mean())),1); r["dstmodel_min"]=round(float(o.dst_model.min())); 
    res[k]=r; g.to_pickle(f"work/g_{k}.pkl"); o.to_pickle(f"work/o_{k}.pkl")
print(pd.DataFrame(res)[["B","A","C"]].to_string())
json.dump(res,open("work/metrics.json","w"),indent=1)
# Nov 2025 storm detail
o=om["A"]; s=o.loc["2025-11-11 18:00":"2025-11-13 12:00",["bz_gsm_nT","flow_speed_kms","flow_pressure_nPa","dst_nT","dst_model","kp_x10"]]
print(s.iloc[::3].round(1).to_string())
g=go["A"]; print(g.loc["2025-11-10":"2025-11-14","flux_pfu"].resample("12h").agg(["median","max"]).round(0).to_string())
# GOES-16 / GOES-19 overlap (Dec 2024), files written by prepare_goes.py: median ratio per telescope
import os as _os
if _os.path.exists(D+"goes_overlap_g16.csv"):
    a=pd.read_csv(D+"goes_overlap_g16.csv",parse_dates=["time_utc"]).set_index("time_utc")
    b=pd.read_csv(D+"goes_overlap_g19.csv",parse_dates=["time_utc"]).set_index("time_utc")
    ov={}
    for t in [f"flux_etel{i}" for i in range(1,6)]:
        j=pd.concat([a[t],b[t]],axis=1,keys=["g16","g19"]).dropna(); j=j[(j.g16>100)&(j.g19>100)]
        q=(j.g16/j.g19); ov[t]=dict(n=int(len(j)),median=round(float(q.median()),3),q25=round(float(q.quantile(.25)),3),q75=round(float(q.quantile(.75)),3))
    print("GOES-16/GOES-19 ratio, Dec 2024 overlap (both > 100 pfu):",ov)
    res["overlap_g16_over_g19"]=ov; json.dump(res,open("work/metrics.json","w"),indent=1,default=str)
