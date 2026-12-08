"""Compare each MPS-HI electron telescope against the daily maximum quoted in the
SWPC electron alert messages, and look at the fill values in the 2023 file.
Run from this folder: python check_goes_telescope.py"""
import pandas as pd, numpy as np
D="data/"
al=pd.read_csv(D+"alerts.csv"); tels=[f"flux_etel{i}" for i in range(1,6)]
for k in "ABC":
    g=pd.read_csv(D+f"goes_e2_{k}.csv",parse_dates=["time_utc"]).set_index("time_utc")
    dmax=g[tels].resample("1D").max()
    c=al[(al.window==k)&al.yesterday_max_flux_pfu.notna()].copy()
    c["day"]=pd.to_datetime(c.issue_time_utc).dt.floor("1D")-pd.Timedelta(days=1)
    c=c[c.day.isin(dmax.index)]; c=c.reset_index(drop=True)
    m=dmax.loc[list(c.day)]; y=c.yesterday_max_flux_pfu.values
    print(f"\n{k}: n={len(c)} continuation msgs; ratio (telescope daily max / SWPC yesterday max): median, and median |log10 ratio|")
    for t in tels:
        r=m[t].values/y; r=r[np.isfinite(r)]
        print(f"  {t}: n={len(r)} median ratio {np.median(r):.2f}  IQR {np.percentile(r,25):.2f}-{np.percentile(r,75):.2f}  med|log10| {np.median(np.abs(np.log10(r))):.3f}")
    # yaw-dependent best telescope
    yaw=g.yaw_flip_flag.resample("1D").median().loc[list(c.day)].values
    for yv in np.unique(yaw[~np.isnan(yaw)]):
        s=yaw==yv; print(f"  yaw={yv:.0f} n={s.sum()}: "+"  ".join(f"T{i+1} {np.nanmedian(m[t].values[s]/y[s]):.2f}" for i,t in enumerate(tels)))
    # first ALERT threshold time vs telescope first crossing that day
    a=al[(al.window==k)&(al.alert_type=="ALERT")]
    for _,r in a.head(4).iterrows():
        t0=pd.Timestamp(r.threshold_reached_or_begin_utc); day=g.loc[t0.floor("1D"):t0.floor("1D")+pd.Timedelta(hours=23,minutes=59)]
        fc={t[-1]:(day[t]>=1000).idxmax().strftime("%H:%M") if (day[t]>=1000).any() else "none" for t in tels}
        print("   alert",t0.strftime("%m-%d %H:%M"),"first >=1000 per telescope",fc)
    # fills in B: what are neighbours
    f=g.flux_etel4.isna(); 
    print(f"  fill T4 {f.sum()}; fills by UT hour (top): {g[f].index.hour.value_counts().sort_index().to_dict() if k=='B' else ''}")
    if k=="B":
        nb=g.flux_etel4.shift(1)[f & g.flux_etel4.shift(1).notna()]
        print("  value just before a fill run: median %.1f, 90th pct %.1f, max %.1f"%(nb.median(),nb.quantile(.9),nb.max()))
        print("  lowest nonfill values quantiles", g.flux_etel4.quantile([.01,.05,.1]).round(1).to_dict())
        dd=g.flux_etel4.resample("1D").agg(["count","max"]); print("  days with <144 valid samples:",(dd["count"]<144).sum(),"; of those, days with max>=1000:",((dd["count"]<144)&(dd["max"]>=1000)).sum())
        print("  fill fraction when any other telescope valid:", (f & g[tels].notna().any(axis=1)).sum())
