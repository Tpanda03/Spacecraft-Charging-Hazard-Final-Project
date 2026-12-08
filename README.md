# Analysis scripts, MMAE 552 final project

Tejash Panda, Fall 2026

Reference notes on the scripts behind the progress slides: what each one does, what it reads and writes, and the order to run them. These are first-pass, exploratory scripts. Nothing here is final.

## Folder layout

    background_calcs.py
    check_data.py
    check_goes_telescope.py
    compute_metrics.py
    make_figures.py
    data/       the nine CSV files go here (not included, about 10 MB)
    work/       intermediate tables written by compute_metrics.py
    figures/    PNG output

Run everything from this folder. Tested with Python 3.13, pandas 3.0, numpy 2.5, matplotlib 3.11, netCDF4.

## Input files (data/)

| File | Contents |
|---|---|
| omni_A.csv, omni_B.csv, omni_C.csv | OMNI hourly: Bz GSM, proton temperature and density, flow speed, pressure, Kp x 10, sunspot number, Dst, AE, F10.7, spacecraft IDs |
| goes_e2_A.csv, goes_e2_B.csv, goes_e2_C.csv | GOES East SEISS MPS-HI, 5-minute averages of the >2 MeV integral electron channel (E11), all five telescopes plus quality counts and yaw-flip flag |
| alerts.csv | SWPC ">2 MeV flux exceeded 1000 pfu" alerts and continuations |
| proton_events.csv | >10 MeV proton events (10 pfu or more) with start, max and end times |
| storms.csv | Days with Kp of 7- or higher, from the GFZ Kp file |

Windows: A = 1 Sep to 30 Nov 2025, B = 1 Sep to 30 Nov 2023, C = 1 Sep to 15 Nov 2026. All times UTC. Blank cells are fill or missing values.

The CSVs were made separately from the OMNIWeb hourly listings and the NCEI netCDF files. The download and conversion scripts are not in this folder. Source URLs, download date and per-file caveats are in the README that came with the data.

## Run order

0. `python prepare_omni.py <folder with omni2_h0s_mrg1hr_*.nc>` and `python prepare_goes.py <step_2_data folder>`
   (convert the downloaded netCDF files to the CSVs below; added December 2026)
1. `python check_data.py`
2. `python check_goes_telescope.py`
3. `python compute_metrics.py`
4. `python make_figures.py`
5. `python identify_streams.py`  (needs data/omni_search_YYYY.csv, see below)
6. `python classify_streams.py`  (needs data/donki_ips_YYYY.json, downloads it if missing)
7. `python event_aligned_test.py` (needs the work/ tables from steps 3 and 6)

Extra inputs for steps 5-6 (added December 2026):

| File | Contents |
|---|---|
| omni_search_2023.csv, omni_search_2025.csv, omni_search_2026.csv | OMNI hourly, 20 Jul to 5 Dec: time_utc, flow_speed_kms, b_mag_nT (field magnitude average, OMNI word 9) |
| donki_ips_2023.json, donki_ips_2025.json, donki_ips_2026.json | DONKI interplanetary shocks at Earth, 20 Jul to 5 Dec, from https://kauai.ccmc.gsfc.nasa.gov/DONKI/WS/get/IPS?startDate=YYYY-07-20&endDate=YYYY-12-05&location=Earth |

`background_calcs.py` is standalone and does not read any data.

## What each script does

### background_calcs.py

Back-of-envelope numbers used on the background slide. No data files.

- Dst from the O'Brien and McPherron (2000) model for a constant V and Bz held for a few hours. Q = -4.4 (VBs - 0.49) nT/h, tau = 2.40 exp[9.74 / (4.69 + VBs)] h, VBs in mV/m.
- Debye length at geosynchronous orbit for a few temperature and density pairs.
- Internal charging: converts a >2 MeV flux in pfu to a current density, assuming an isotropic flux over a hemisphere and that every electron is deposited (upper bound). Also the dielectric relaxation time, epsilon times resistivity, for FR4, Kapton and Teflon using textbook resistivities.
- Drag decay rate for a circular low Earth orbit. Not used in the report.
- Sun to L1 and L1 to Earth travel times for several speeds.

### check_data.py

Prints, for each window: row counts, time step, duplicate times, min / median / mean / max of the main OMNI columns, time of minimum Dst and maximum Kp, spacecraft ID counts, GOES quality flag and yaw flag counts, and per-telescope flux statistics. Also prints the proton event and storm tables.

Used to confirm that the files are complete and that known storms show up at the right times (Dst minimum of -217 nT on 12 Nov 2025, -163 nT on 5 Nov 2023).

### check_goes_telescope.py

The MPS-HI files have five electron telescopes and the NOAA documentation does not say which one SWPC uses for its alerts. This script takes the "yesterday maximum" flux quoted in each SWPC continuation message and compares it with the daily maximum of each telescope.

Result: telescope 4 matches to the digit (ratio 1.00) for all messages in A and B. So `flux_pfu` in the GOES files (telescope 4) is the right column to use. In window C a few messages quote a maximum from the issue day itself, so the previous-day comparison does not apply to those.

Also looks at the fill values in the 2023 file: 7104 of 26208 samples on telescope 4, concentrated at low flux and in the 00 to 10 UT hours. No day with fewer than half its samples reaches 1000 pfu.

### compute_metrics.py

Main numbers for the results slide. For each window:

- Solar wind speed: mean, median, percent of valid hours above 500 and 600 km/s.
- Storm hours per 30 days: Kp x 10 of 47 or more (Kp 5-), 67 or more (Kp 7-), Dst below -50 and -100 nT.
- Autocorrelation of hourly speed at 7, 14, 20 and 27 days.
- Electron flux: samples inside a proton event (start to end from proton_events.csv) are masked first. Then days with any 5-minute sample at or above 1000 pfu, percent of samples above 1000 pfu, median flux.
- Fluence per day: sum of flux x 300 s, in electrons per cm2 per sr. Two versions: fill counted as zero (lower bound) and fill interpolated in time.
- Cross-check of GOES exceedance days against the alert list.
- Correlation of daily mean speed with log10 of daily mean flux at lags of 0 to 5 days.
- Dst model: O'Brien and McPherron stepped hourly with the measured V, Bz and pressure. Model Dst = Dst* + 7.26 sqrt(P) - 11. Reports correlation and RMS error against observed Dst.

Writes `work/metrics.json` and one table per window (`work/o_*.pkl`, `work/g_*.pkl`) for the figure script.

### prepare_omni.py, prepare_goes.py

prepare_omni.py converts the CDAWeb OMNI hourly netCDF files into data/omni_search_YYYY.csv (20 Jul to 5 Dec) and the window files omni_A/B/C.csv. Sunspot number and F10.7 are not in those downloads and are left blank.

prepare_goes.py converts the NCEI MPS-HI and SGPS netCDF files into data/goes_e2_A/B/C.csv, data/goes_overlap_g16/g19.csv (December 2024 overlap) and data/proton_events_sgps.csv. The proton list marks intervals when an approximate >10 MeV integral flux from SGPS is at or above 10 pfu. compute_metrics.py and make_figures.py use data/proton_events.csv (the SWPC list) when it exists and the SGPS list otherwise; the SWPC alert file alerts.csv is optional.

### identify_streams.py

Finds stream onsets with the Grandin et al. (2019) criteria on 3-hour running means of V and |B|: dB/dt > 0.6 nT/h, V(t0) <= 450 km/s, V(t0+24 h) - V(t0) > 30 km/s, V >= 500 km/s within 72 h. Candidates under 3 days apart are merged (lowest V(t0) kept). A stream ends when V drops below 450 km/s after its first-72-h peak; a candidate starting before the previous stream has ended is part of it. Peak speed is the maximum over the whole stream. Writes work/streams.csv and prints Table 2 (count, mean duration, mean peak speed, percent of time in streams).

### classify_streams.py

A CME arrival is a DONKI shock at Earth linked to a CME. CME-dominated: a CME arrival within 12 h of the onset or of the peak-speed time. Stream + CME: otherwise, a CME arrival between onset minus 1 day and the stream end. Clean: none in that interval. Writes work/streams_classified.csv.

### event_aligned_test.py

Labels days -3 to +10 after each onset as exceedance (any 5-min sample >= 1000 pfu, proton events masked) or not, and compares with 3000 random-onset trials (onset days drawn without replacement within each window, seed 552). One-sided p-values for days 0-2 (lower) and +3 to +7 (higher), for all streams, each window and each category. Also inside versus outside stream intervals. Writes work/event_aligned.json and figures 4 and 5.

### make_figures.py

Reads the tables in work/ and writes three PNGs to figures/.

- `fig1_window_stacks.png`: one column per window, four rows: speed, Bz, Dst, and hourly mean >2 MeV flux (log axis). Dashed lines at 500 km/s and 1000 pfu. Gray bands are proton events.
- `fig2_speed_and_fluence.png`: left, speed distributions in 25 km/s bins as percent of valid hours; right, cumulative fluence against days since 1 Sep.
- `fig3_nov2025_dst_model.png`: observed and modeled Dst for 10 to 16 Nov 2025.

Colors are fixed per window: orange 2023, blue 2025, green 2026.

## Things to keep in mind

- 2023 is GOES-16 and 2025 / 2026 are GOES-19. Separate calibrations, so part of the 2023 to 2025 difference in flux could be instrumental.
- Exceedance days use any single 5-minute sample at or above 1000 pfu. This gives more days than SWPC alerted on (25 vs 19, 46 vs 38, 48 vs 38).
- The Kp column is 3-hourly Kp repeated for each hour, so "storm hours" are in steps of 3.
- Window C solar wind ends 5 Nov 2026 (field ends 29 Oct), while the electron data run to 15 Nov. Speed statistics for C cover fewer days.
- Dst is provisional (quick-look from Oct 2026) and AE is quick-look. AE is read but not used.
- The Dst model holds its state through gaps in the solar wind data. It underestimates the 12 Nov 2025 minimum (-188 vs -217 nT).
- Figures still need to be redone in MATLAB (`readtable` for the CSVs).
