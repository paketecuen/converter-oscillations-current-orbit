# Geometric Analysis of Converter-Driven Oscillations From the Three-Phase Current Orbit

Code, data and figure sources for the manuscript

> F. G. Montoya, A. Alcayde, F. M. Arrabal-Campos, S. Sánchez Acevedo and
> J. Ventura, "Geometric Analysis of Converter-Driven Oscillations From the
> Three-Phase Current Orbit," submitted to IEEE Transactions on Power
> Delivery, 2026.

F. G. Montoya, A. Alcayde, F. M. Arrabal-Campos and J. Ventura are with the
Universidad de Almería, Spain. S. Sánchez Acevedo is with SINTEF Energy
Research, Trondheim, Norway. Corresponding author: Francisco G. Montoya.

The releases of this repository are archived in Zenodo. The DOI of all
versions is
[10.5281/zenodo.24758443](https://doi.org/10.5281/zenodo.24758443).

The manuscript treats the current of a three-wire converter as a vector in a
plane and compares successive turns of its orbit using geometric algebra. The
difference between two turns, the chord, cancels the fundamental and its
stationary harmonics and separates a modulation of the magnitude from a
modulation of the angle. Their quotient, the turn spinor, measures the balance
of the two components mirrored about the fundamental. A sustained oscillation
is detected when the orbit returns after a delay and a rotation, and ratios of
oriented areas provide a growth rate. This repository contains the monitor
that implements these readings, the comparators, the records and scoring
tables of the simulation campaign, the data and sources of the figures, and
the scripts that check the numbers quoted in the manuscript.

All records are simulations of the open-source
[VSC_Lib](https://github.com/l2ep-epmlab/VSC_Lib) converter models, sampled at
10 kS/s. No hardware record is used.

## Contents

| Path | Content |
|---|---|
| `experiments/e2/` | Geometric monitor `geo_v5.m` with its helpers (`e2_*.m`), the comparators (`cmp_*.m`), the synthetic development controls and sweeps, and the freeze record `FREEZE_geo_v5.txt`. |
| `experiments/e3/` | Capture and analysis of the grid-following records: sustained oscillation, continuation, restart from the oscillating state and synchronization intervention. |
| `experiments/e5/` | Capture and analysis of the switched models. |
| `experiments/e6/` | Held-out campaign: capture scripts, record manifests, perturbation generator, window table and scoring. The files with the suffix `_batch1` belong to the first pass, with 30 records. |
| `experiments/e7/` | Position and tangent (hodograph) readings of the orbit. |
| `experiments/e8/` | Voltage-referenced orbits: voltage-frame current, product, quotient and per-phase power vector. |
| `validation/` | Scoring with the chronological latch, checks of the exact bound and of the area estimator, and replay of the E8 controls. |
| `code/` | Export of the figure data and checks of the numbers of the converter examples. |
| `figs/` | pgfplots sources (`src/`) and plotted data (`data/`) of the figures of the manuscript and of its supplementary material. |
| `records/` | The two raw records behind the figures and the modal analysis. |
| `SHA256SUMS` | SHA-256 digests of all files. |

### Where each result comes from

| Manuscript | Files |
|---|---|
| Sustained oscillation (Figs. 1 and 2): return after 47.2 ms with a rotation of 129.7° | `records/e3c_showcase30.mat`, `code/export_fig_data.m`, `code/check_fig2*.m`, `validation/build_evidence.py` |
| Growing oscillation (Fig. 3): growth rate from areas and from the chord norm | `records/e3c_e4x_wV_0250.mat`, `code/check_bound_area.m`, `validation/build_evidence.py` |
| Exact polarization bound | `code/check_bound_area.m`, `validation/build_evidence.py` |
| Frozen decision rule | `experiments/e2/geo_v5.m`, `e2_opts.m`, `e2_decide.m`, `FREEZE_geo_v5.txt` |
| Campaign scores (Table I) | `experiments/e6/E6_windows.csv`, `validation/E6_chronological.csv`, `validation/results.json` |
| Voltage-referenced readings (Fig. 4 and the E8 tables) | `experiments/e8/`, `validation/E8_chronological.csv`, `validation/scores.json`, `validation/geometry.json` |
| First alarm on the growing record | `code/check_latency.m` |
| Development sweeps, tangent reading, continuation and weak-grid figures of the supplementary material | `experiments/e2/E2_sweep_*.csv`, `experiments/e7/`, `experiments/e3/`, `validation/replay_e8.m` |

## Frozen monitor and scoring order

The decision rule and the thresholds of the monitor were frozen on 18 October
2026, before the held-out records were captured.
`experiments/e2/FREEZE_geo_v5.txt` lists the SHA-256 digests of the frozen
files and of the comparators, with a later implementation note for
`e2_retspec.m` and `cmp_mpencil.m`. The digests in `SHA256SUMS` can be compared
with that record.

The files in `experiments/` are published as they were run. Only the header
comments of `cmp_frenet.m` and `verify_e7.m` in `experiments/e7/v2/`, and one
path in the second, were edited for this release. The freeze record mentions
development notes and intermediate runs that are not part of this repository.

After the campaign, the order of two scoring steps was corrected. The rule
keeps a loss-of-synchronism alarm for the later windows of a record, and the
original scorer removed the transient windows before applying that latch.
`experiments/e6/E6_scored.csv` and `experiments/e8/E8_scored.csv` keep the
original order. `validation/E6_chronological.csv` and
`validation/E8_chronological.csv` apply the latch over all chronological
windows first, and the manuscript reports these.

## Running the checks

The scripts were run with MATLAB R2024a and the Signal Processing Toolbox,
Python 3.8 with the packages in `validation/requirements.txt`, and LuaLaTeX
with pgfplots (TeX Live 2024).

The following run with the files of this repository alone.

```matlab
addpath code
check_bound_area   % exact bound and growth from areas
check_latency      % first alarm on the growing record
check_fig2         % return residuals of Fig. 2 (also check_fig2b, check_fig2c)
addpath validation
replay_e8          % 26 synthetic E8 controls and the weak-grid sweep
```

```bash
python3 validation/build_evidence.py   # campaign scores with the chronological latch, bound, modal checks, growth
python3 validation/audit_e8.py         # E8 scores with the chronological latch
python3 code/split_fig_data.py         # plotting selections of two exported tables
python3 code/interpolate_fig3.py       # guide curves of Fig. 3(c)
make figures                           # figures as PDF from figs/src and figs/data
make check                             # digests
```

The console output of each MATLAB check is stored next to it as a `.log`
file. The Python scripts rewrite `validation/E6_chronological.csv`,
`results.json`, `E8_chronological.csv`, `scores.json` and the data files listed
below. With NumPy 1.24 and SciPy 1.10 they reproduce the stored files byte for
byte. `replay_e8` rewrites `figs/data/figS5_weakgrid.dat` identically, and
`validation/replay_e8.mat` with a new time stamp.

### Figure data

| Script | Files in `figs/data/` |
|---|---|
| `code/export_fig_data.m` | `fig1_*.dat`, `fig2_returns.dat`, `fig3_areas.dat`, `figS2_*.dat`, `figS3_fm.dat`, `figS3_ramp.dat`, `figS4_*.dat` |
| `code/split_fig_data.py` | `fig2_theta.dat`, `figS3_am_*.dat`, `figS3_pm_*.dat` |
| `code/interpolate_fig3.py` | `fig3_guides.dat` |
| `validation/audit_geometry_e8.py` | `fig4_invariants.dat` |
| `validation/replay_e8.m` | `figS5_weakgrid.dat` |

Fig. S1 is analytic and has no data file.

## Records

`records/` contains the sustained weak-grid oscillation
(`e3c_showcase30.mat`: GFL_test, grid inductance 0.8 mH, short-circuit ratio
of about 1.9, PLL natural frequency 240 rad/s, 30 s) and the growing
voltage-loop oscillation (`e3c_e4x_wV_0250.mat`: grid inductance 0.5 mH, PLL
240 rad/s, voltage loop 250 rad/s, 6 s). Each file holds the time vector `t`,
the PCC currents `IG` and voltages `VM` in per unit, the active and reactive
power `PP` and `QQ`, the frequency signal of the converter `FF`, and the
simulation settings in `info`.

The other records are not included because of their size. They are
regenerated by the capture scripts in `experiments/e3/`, `e5/` and `e6/`,
which require Simulink and VSC_Lib R2021a in `~/Documents/MATLAB/VSC_Lib`.
The scripts change parameters in memory and do not save any model. They write
the records to `~/Documents/MATLAB/vsc_lib_work`, and the scripts in
`experiments/` read them from that folder. The scripts in `code/` and
`validation/` read `records/`.

| Script | Records needed besides the two in `records/` |
|---|---|
| `code/export_fig_data.m` | Continuation, restart and intervention records of `experiments/e3/capture_e3*.m` (Fig. S4). With them it reproduces its 16 data files byte for byte. |
| `validation/audit_geometry_e8.py` | Five further E3 records. Set `RECORDS_DIR` to their folder. |
| `validation/replay_e8.m`, last step | Six E3 records in `~/Documents/MATLAB/vsc_lib_work`. The step is skipped if they are absent. |
| `experiments/e6/run_e6.m`, `experiments/e8/run_E8_heldout.m` | The 40 campaign records of `experiments/e6/capture_e6*.m`. |
| `experiments/e2/run_E2.m`, `experiments/e7/run_E7.m`, `experiments/e8/run_E8.m` | Development records from earlier captures of the same models (`capture03.mat`, `e1b_cases.mat`, `gfl_sustained_v2.mat`), which this repository does not regenerate. |

## Scope

The records are simulations of third-party models. No hardware record and no
independent plant eigenvalue reference is included. The held-out campaign was
scored with a rule frozen beforehand. After a first scoring pass, the
frequency-perturbation synthesis and the treatment of pole-slip windows were
corrected and ten records were added, and both passes are kept. The
development controls served to choose the implementation before the freeze,
so their scores are not independent evidence. The comparators are in-house
implementations of published estimators with one configuration per method.
The class that the monitor calls STABLE means that no departure from periodic
operation was detected in the band and the window. It is not a certificate of
stability.

## License

- Code and figure sources: MIT License (`LICENSE`).
- Records, plotted data and tables: Creative Commons Attribution 4.0
  International (`LICENSE-DATA.md`).
- VSC_Lib is not redistributed here. It is available from its authors under
  the MIT License, and they request that publications using the models cite
  the references listed in its README.
