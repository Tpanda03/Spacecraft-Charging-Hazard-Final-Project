"""Figures 1-3 from the tables written by compute_metrics.py. Output goes to figures/.
Run from this folder: python make_figures.py"""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.dates as md, os
D="data/"; OUT="figures/"
COL={"B":"#eb6834","A":"#2a78d6","C":"#1baf7a"}; INK="#0b0b0b"; SEC="#52514e"; SURF="#fcfcfb"; GRID="#e4e3df"
NAME={"B":"2023: Sep-Nov (before maximum)","A":"2025: Sep-Nov (after maximum)","C":"2026: Sep 1-Nov 15"}
LEG={"B":"Sep-Nov 2023","A":"Sep-Nov 2025","C":"Sep 1-Nov 15 2026"}
plt.rcParams.update({"figure.facecolor":SURF,"axes.facecolor":SURF,"axes.edgecolor":GRID,"axes.labelcolor":SEC,"xtick.color":SEC,"ytick.color":SEC,
 "text.color":INK,"axes.grid":True,"grid.color":GRID,"grid.linewidth":0.6,"axes.spines.top":False,"axes.spines.right":False,"font.size":13,"axes.titlesize":14,"axes.titleweight":"bold","axes.titlelocation":"left"})
o={k:pd.read_pickle(f"work/o_{k}.pkl") for k in "ABC"}; g={k:pd.read_pickle(f"work/g_{k}.pkl") for k in "ABC"}
pe=pd.read_csv(D+"proton_events.csv" if os.path.exists(D+"proton_events.csv") else D+"proton_events_sgps.csv"); pe=pe[pe.threshold.str.contains("S1")]
a=g["A"]; f=a.flux_pfu.where(~a.sep); print("A masked peak at",f.idxmax(),f.max())
# ---- Fig 1: stacks
fig,ax=plt.subplots(4,3,figsize=(16,8.5),sharey="row")
rows=[("flow_speed_kms","Solar wind speed (km/s)"),("bz_gsm_nT","IMF Bz GSM (nT)"),("dst_nT","Dst (nT)")]
for j,k in enumerate("BAC"):
    x0=pd.Timestamp(f"{o[k].index[0].year}-09-01",tz="UTC"); x1=pd.Timestamp(f"{o[k].index[0].year}-12-01",tz="UTC")
    for i,(c,l) in enumerate(rows):
        ax[i,j].plot(o[k].index,o[k][c],color=COL[k],lw=0.9)
        if j==0: ax[i,j].set_ylabel(l)
    ax[0,j].axhline(500,color=SEC,lw=0.8,ls="--"); ax[0,j].set_title(NAME[k])
    ax[1,j].axhline(0,color=SEC,lw=0.6)
    fl=g[k].flux_pfu.resample("1h").mean(); ax[3,j].plot(fl.index,fl,color=COL[k],lw=0.9); ax[3,j].set_yscale("log"); ax[3,j].set_ylim(1,5e4)
    ax[3,j].axhline(1000,color=SEC,lw=0.8,ls="--")
    for _,e in pe[pe.window==k].iterrows():
        for i in range(4): ax[i,j].axvspan(pd.Timestamp(e.start_utc),pd.Timestamp(e.end_utc),color="#b9b8b2",alpha=0.45,lw=0)
    for i in range(4):
        ax[i,j].set_xlim(x0,x1); ax[i,j].xaxis.set_major_locator(md.MonthLocator()); ax[i,j].xaxis.set_major_formatter(md.DateFormatter("%b %-d"))
        if i<3: ax[i,j].tick_params(labelbottom=False)
ax[3,0].set_ylabel(">2 MeV electron flux (pfu)")
ax[0,0].text(0.01,0.93,"dashed: 500 km/s",transform=ax[0,0].transAxes,color=SEC,fontsize=10,va="top")
ax[3,0].text(0.01,0.07,"dashed: 1000 pfu alert level; gray bands: solar proton events (electron data invalid)",transform=ax[3,0].transAxes,color=SEC,fontsize=10)
fig.tight_layout(); fig.savefig(OUT+"fig1_window_stacks.png",dpi=140); plt.close(fig)
# ---- Fig 2: V distribution + cumulative fluence
fig,ax=plt.subplots(1,2,figsize=(13,4.8))
bins=np.arange(250,1000,25)
for k in "BAC":
    v=o[k].flow_speed_kms.dropna(); h,_=np.histogram(v,bins=bins); ax[0].step(bins[:-1],100*h/len(v),where="post",color=COL[k],lw=2,label=f"{LEG[k]}: {100*(v>500).mean():.0f}% of hours above 500 km/s")
ax[0].axvline(500,color=SEC,lw=0.8,ls="--"); ax[0].set_xlabel("Solar wind speed (km/s), 25 km/s bins"); ax[0].set_ylabel("Share of valid hours (%)"); ax[0].set_title("Solar wind speed distribution at L1"); ax[0].legend(frameon=False,fontsize=11)
for k in "BAC":
    f=g[k].flux_pfu.where(~g[k].sep).fillna(0); cum=(f*300).cumsum(); d=(cum.index-cum.index[0]).total_seconds()/86400
    ax[1].plot(d,cum,color=COL[k],lw=2); ax[1].text(d[-1]+0.8,cum.iloc[-1],LEG[k],color=INK,va="center",fontsize=11)
ax[1].set_xlim(0,104); ax[1].set_xlabel("Days since Sep 1"); ax[1].set_ylabel("Cumulative >2 MeV fluence (electrons cm$^{-2}$ sr$^{-1}$)"); ax[1].set_title("Cumulative >2 MeV electron fluence, GOES East")
fig.tight_layout(); fig.savefig(OUT+"fig2_speed_and_fluence.png",dpi=140); plt.close(fig)
# ---- Fig 3: Nov 2025 Dst model
s=o["A"].loc["2025-11-10":"2025-11-16"]; fig,ax=plt.subplots(figsize=(10,4.5))
ax.plot(s.index,s.dst_nT,color=INK,lw=2,label="Observed Dst (Kyoto provisional)"); ax.plot(s.index,s.dst_model,color=COL["A"],lw=2,label="O'Brien-McPherron model from Wind V, Bz, pressure")
e=pe[pe.window=="A"].iloc[0]; ax.axvspan(pd.Timestamp(e.start_utc),pd.Timestamp(e.end_utc),color="#b9b8b2",alpha=0.35,lw=0); ax.text(pd.Timestamp(e.start_utc)+pd.Timedelta(hours=2),38,"solar proton event",color=SEC,fontsize=10)
ax.set_ylabel("Dst (nT)"); ax.set_title("12 November 2025 storm: measured and modeled Dst"); ax.legend(frameon=False,loc="lower right"); ax.xaxis.set_major_formatter(md.DateFormatter("%b %-d")); ax.set_xlim(s.index[0],s.index[-1])
fig.tight_layout(); fig.savefig(OUT+"fig3_nov2025_dst_model.png",dpi=140); plt.close(fig)
