# Coronal-hole high-speed streams and spacecraft charging hazard, Solar Cycle 25

Analysis code for the MMAE 552 (Space Environment) final project at Illinois Institute of Technology, Fall 2026:

> Coffer, G. & Panda, T. *The Association of Coronal-Hole High-Speed Streams with Spacecraft Charging Hazard Detection in the Declining Phase of Solar Cycle 25.* MMAE 552 final report, Illinois Institute of Technology (2026).

The project asks whether coronal-hole high-speed streams (HSSs) are followed by elevated internal-charging hazard at geostationary orbit. Hazard is measured as GOES >2 MeV electron flux at or above the 1,000 pfu SWPC alert level, over three fall windows:

| Key | Window | Satellite | Phase |
|---|---|---|---|
| B | 1 Sep – 30 Nov 2023 | GOES-16 | before solar maximum |
| A | 1 Sep – 30 Nov 2025 | GOES-19 | after solar maximum |
| C | 1 Sep – 15 Nov 2026 | GOES-19 | declining phase |

The one-letter keys appear in the input file names (`omni_A.csv`, `goes_e2_B.csv`, ...). The scripts list and plot the windows in date order (2023, 2025, 2026).

## Main results

- The flux was at or above 1,000 pfu for 9.4% of the time in 2023, 29.2% in 2025 and 32.4% in 2026. With GOES-19 scaled by 0.72, the 2025 and 2026 values are about 25%.
- 27 streams had onsets inside the windows (8, 11 and 8). The 2025 streams were the longest and fastest, and covered 66% of that window.
- Across all 27 streams, exceedance days were less likely on days 0–2 after onset (35% against 48% for random onsets, p = 0.025) and more likely on days +3 to +7 (59% against 49%, p = 0.062). The later rise was strongest for clean streams (78% against 52%, p = 0.011) and absent for CME-dominated events.

## Repository layout

```
common.py                 shared settings: windows, folders, proton events, plot style
prepare_omni.py           OMNI netCDF  -> data/omni_*.csv
prepare_goes.py           GOES netCDF  -> data/goes_*.csv, data/proton_events_sgps.csv
check_data.py             sanity checks on the input CSVs
check_goes_telescope.py   which MPS-HI telescope matches the SWPC alerts
compute_metrics.py        Table 1, solar-wind statistics, Dst model -> work/
make_figures.py           Figures 1-3
identify_streams.py       HSS onsets and ends (Table 2) -> work/streams.csv
classify_streams.py       clean / stream + CME / CME-dominated -> work/streams_classified.csv
event_aligned_test.py     random-onset test (Table 3), Figures 4-5
background_calcs.py       order-of-magnitude numbers for the background section (no data)
data/                     inputs (DONKI files included; the rest are made by the prepare scripts)
work/                     intermediate tables (not tracked)
figures/                  Figures 1-5 as used in the report
results/                  stream list and result tables from the report run
```

## Requirements

Python 3.13 with pandas 3.0, NumPy 2.5, Matplotlib 3.11 and netCDF4:

```
pip install -r requirements.txt
```

## Data

The large inputs are not in the repository. Download them into one folder and convert them with the two prepare scripts.

| Data set | Source | Used for |
|---|---|---|
| OMNI hourly (`omni2_h0s_mrg1hr_*.nc`), 20 Jul – 5 Dec of each year | NASA SPDF / CDAWeb, [doi:10.48322/1shr-ht18](https://doi.org/10.48322/1shr-ht18) | V, \|B\|, Bz GSM, pressure, Kp, Dst |
| GOES-R SEISS MPS-HI L2 5-minute averages | [NOAA NCEI](https://www.ncei.noaa.gov/access/metadata/landing-page/bin/iso?id=gov.noaa.ncei.swx%3Aseis-l2-goesr) | >2 MeV electron flux, telescopes 1–5 |
| GOES-R SEISS SGPS L2 5-minute averages | same | >10 MeV proton mask |
| MPS-HI, GOES-16 and GOES-19, 1–25 Dec 2024 | same | GOES-16/GOES-19 overlap ratio |
| DONKI interplanetary shocks at Earth (`data/donki_ips_*.json`, included) | [NASA CCMC DONKI](https://ccmc.gsfc.nasa.gov/tools/DONKI/) | CME classification |

Optional files, read when present in `data/`:

- `proton_events.csv`: SWPC proton event list (window, threshold, start_utc, max_utc, end_utc). If it is missing, the SGPS-derived list from `prepare_goes.py` is used. The report used the SGPS list; `compute_metrics.py` prints which list it used.
- `alerts.csv`: SWPC >2 MeV electron alerts and continuations. Needed only by `check_goes_telescope.py` and the alert cross-check in `compute_metrics.py`.
- `storms.csv`: days with Kp of 7- or higher. Printed by `check_data.py` only.

Dst comes from OMNI, which takes it from the WDC for Geomagnetism, Kyoto. It is provisional through 30 September 2026 and quick-look after that. In 2026 the OMNI magnetic-field data end on 12 November, so the 2026 stream search stops there.

## Running

Run everything from the repository root, in this order:

```
python prepare_omni.py <folder with omni2_h0s_mrg1hr_*.nc>
python prepare_goes.py <folder with the GOES netCDF subfolders>   # layout in the script's docstring
python check_data.py                 # optional
python check_goes_telescope.py       # optional, needs data/alerts.csv
python compute_metrics.py
python make_figures.py
python identify_streams.py
python classify_streams.py           # downloads the DONKI files if they are missing
python event_aligned_test.py
```

The random-onset test uses 3,000 trials with seed 552, so the p-values reproduce exactly.

The `results/` folder holds the output of the run used for the report: `streams.csv` (all identified streams with onset, peak, end and CME class; `onset_in_window` marks the 27 used in the analysis), `metrics.json` (Table 1 and the window statistics) and `event_aligned.json` (Table 3 and Figure 5). Rerunning the scripts on the same downloads reproduces them exactly.

| Report item | Script | Output |
|---|---|---|
| Table 1 | `compute_metrics.py` | `work/metrics.json` |
| Table 2 | `identify_streams.py`, `classify_streams.py` | printed, `work/streams_classified.csv` |
| Table 3 | `event_aligned_test.py` | printed, `work/event_aligned.json` |
| Figures 1–3 | `make_figures.py` | `figures/fig1_window_stacks.png`, `fig2_speed_and_fluence.png`, `fig3_nov2025_dst_model.png` |
| Figures 4–5 | `event_aligned_test.py` | `figures/fig4_daily_flux.png`, `fig5_event_aligned.png` |

## Method summary

- **Electron flux.** Telescope 4 (equatorial) of the MPS-HI >2 MeV integral channel. Its daily maximum matches the previous-day maximum quoted in every SWPC continuation message in 2023 and 2025 (median ratio 1.00). Samples are masked while the >10 MeV proton flux is at or above 10 pfu.
- **Exceedance day.** A UT day with at least one valid 5-minute sample at or above 1,000 pfu. An episode is a run of consecutive exceedance days.
- **GOES-16/GOES-19 sensitivity.** The 2025 and 2026 analysis is repeated with the flux scaled by 0.72, the NOAA median ratio for telescope 4. Our own December 2024 overlap gives 0.71.
- **Streams.** Grandin et al. (2019) criteria on 3-hour running means: dB/dt > 0.6 nT/h, V(t0) ≤ 450 km/s, a gain of more than 30 km/s over 24 h, and V ≥ 500 km/s within 72 h. Candidates under 3 days apart are merged, and a stream ends when V falls below 450 km/s after its peak.
- **CME classification.** A CME arrival is a DONKI shock at Earth linked to a CME. A stream is CME-dominated if an arrival falls within 12 h of onset or of peak speed, stream + CME if one falls between onset − 1 day and the stream end, and clean otherwise.
- **Event-aligned test.** Days −3 to +10 after each onset are compared with 3,000 trials of randomly placed onsets (same count per window, drawn without replacement). One-sided p-values are used for days 0–2 (lower) and +3 to +7 (higher).
- **Dst model.** O'Brien & McPherron (2000), hourly forward Euler, started from the pressure-corrected observed Dst. The state is held through data gaps.

## Limitations

- 2023 uses GOES-16 and the later windows use GOES-19, whose data are at provisional maturity. The 0.72 scaling is a sensitivity check, not a cross-calibration.
- 27% of the 2023 telescope-4 samples are fill values, mostly between 04 and 09 UT. Time fractions count them as below threshold, and fluence curves count them as zero.
- The SGPS proton mask approximates the >10 MeV integral, so masked intervals can differ slightly from SWPC event times.
- The test does not control for storm strength or solar-wind pressure.
- With 8–11 streams per window, single-window p-values are uncertain, and all three windows are from the same season.
- Results depend on the stream-detection choices. Varying the smoothing, merging and end criteria, the threshold (500 or 2,000 pfu) and the telescope are the natural first robustness checks.

## References

- Grandin, M., Aikio, A. T. & Kozlovsky, A. (2019). Properties and geoeffectiveness of solar wind high-speed streams and stream interaction regions during solar cycles 23 and 24. *J. Geophys. Res. Space Phys.* 124, 3871–3892.
- O'Brien, T. P. & McPherron, R. L. (2000). An empirical phase space analysis of ring current dynamics: solar wind control of injection and decay. *J. Geophys. Res. Space Phys.* 105, 7707–7719.
- Papitashvili, N. E. & King, J. H. (2020). OMNI hourly data. NASA SPDF. https://doi.org/10.48322/1shr-ht18
- Kress, B. T., Rodriguez, J. V. & Codrescu, S. (2018). GOES-R Series Level 2 SEISS products. NOAA NCEI.
- NOAA SWPC, GOES electron flux: https://www.spaceweather.gov/products/goes-electron-flux
