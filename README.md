# When does smarter battery control pay? — code, models and results

Replication package for:

> M. U. Mujahid, H. Hussain, M. N. Mubbasher, M. Waseem, "When does smarter battery
> control pay? The value of forecasts and optimisation for residential PV–battery
> systems under net billing", submitted to *Applied Energy*, 2026.

Corresponding author: Muhammad Umer Mujahid, umer.mujahid@outlook.com

The study has two layers that share one chain of components:

* **Layer A — converter-level plant.** A switched Simulink model of a 9.84 kWp,
  10 kVA PV–battery–inverter plant, used for efficiency, MPPT, DC-link, weak-grid
  and voltage-dip tests, and for the converter loss map.
* **Layer B — household energy model.** An hourly simulation of 31 measured
  Pakistani household load profiles on the A-1 time-of-use net-billing tariff,
  comparing five controllers against a perfect-foresight linear programme.

---

## The model, and the two problems that were found and fixed

Two problems were found during the work and both are fixed in the deposit.

**The solver step.** At 5 µs the modulator resolves only 40 duty levels per carrier
period instead of 200, which inflates the grid-current distortion from 0.74 % to 1.80 %
at full irradiance. Section 6.1 and Table 6 quantify this. Every main result in the
paper is at 1 µs.

**The battery current loop.** `Saturation2` was limited to ±0.5 and so output 0.5
instead of the DC-link voltage, making the commanded duty 1400 times the intended
(V_bat − PI)/V_dc. The fix sets its limits to 100–1000 V. The error changed the
controller's mode, not the averaged plant behaviour, and no conclusion depends on it;
the paper documents it openly.

**So two models are deposited:**

| File | State | Use it for |
|---|---|---|
| `grid_inv_test_battery_1us_corrected.slx` | 1 µs, corrected loop, `Nn = 10000` | **Reproducing the paper.** This is the model the main results come from |
| `grid_inv_test_battery.slx` | 5 µs, as built, `Nn = 2000` | The step-dependence comparison in Section 6.1, and the starting point the scripts expect |

`battery_fix.m` and `finestep_console.m` both begin from the as-built model and apply
the changes themselves, so run those against `grid_inv_test_battery.slx`.
`save_model_1us.m` is the script that produced the corrected copy.

## Contents

```
code/            Python scripts for the household layer
matlab/          Simulink model, plant scripts, console logs and plant results
data/            Forecast series, household metadata and the converter loss map
results/         CSV result files and the printed summaries behind every table
figures/         The 16 figures as published, and the graphical abstract
```

### code/ — household layer (Python)

| Script | Produces |
|---|---|
| `sim_review.py` | Section 8 in full: primary case, decision map, load-information sets, MPC on 31 homes, loss re-costing, sub-hourly operation, ageing, outages, grid-charging map → `review_*.csv` and `review_*.txt` |
| `sim_precon.py` | Section 7.2 main comparison and the three peak-window scenarios |
| `sim_precon_pvsize.py` | Section 7.3, who gains, and the PV-sizing cases |
| `precon_lorenz_all.py` | Section 7.5, peak-only heuristic, min-charge and power-cap variants, charge at peak start |
| `precon_pr_sensitivity.py` | Section 7.6, PV system factor |
| `sim_precon_econ.py` | Section 7.7, ten-year economics and per-home payback |
| `precon_gridcharge_degradation.py` | Section 7.8, grid charging and the two wear costs |
| `sim_mpc_precon.py`, `mpc_peakwindow.py` | Section 7.4, MPC on the ten highest-use homes |
| `make_figures_v3_final.py` | The household figures |

### matlab/ — converter-level plant

**Models and documentation**

| File | Purpose |
|---|---|
| `grid_inv_test_battery.slx` | The plant model of Section 3 (discrete, Specialized Power Systems) |
| `grid_inv_test_battery_origtracker.slx` | The original per-sample tracker with a pure input capacitor, reported in Table 6 |
| `Model_Report.html` | MATLAB System Design Description: every block and every parameter |
| `model_overview.pdf` | The top-level canvas, exported from the Simulink editor |

**Scripts**

| Script | Runs | Console log |
|---|---|---|
| `battery_fix.m` | Diagnoses the `Saturation2` clamp, then every battery result and the 34-point loss map at 1 µs with the corrected controller | `battery_fix_console.txt` |
| `finestep_console.m` | Step-size sensitivity: duty resolution at 5 µs vs 1 µs, the Table 5 run at 1 µs, the input-filter comparison, and the convergence sweep to 0.25 µs | `finestep_console.txt` |
| `master_rerun.m` | Weak grid, controller gains, measured-power feed-forward, midday without feed-forward, the loss map and the figure data, all with the corrected tracker | `master_rerun_console.txt` |
| `thd_rerun.m` | Recomputes every affected distortion figure with the rectangular-window method | `thd_rerun_console.txt` |
| `revision_runs.m` | Revision-stage reruns | `revision_console.txt` |
| `headline_rerun.m` | The headline efficiency and distortion figures | `headline_rerun_console.txt` |
| `fine_reruns.m` | The 1 µs reruns of the affected cases | `fine_reruns_console.txt` |
| `model_dump.m` | Dumps every block and parameter of the model | `model_dump.txt` |
| `inspect_model.m` | Prints solver settings, step-holding parameters, Step blocks and logged signals. Changes nothing | — |
| `save_model_1us.m` | Writes `grid_inv_test_battery_1us_corrected.slx` from the as-built model | — |
| `bias_test.m`, `check_ammeter.m`, `damper_console.m`, `make_battery_figure.m`, `figexport2.m` | Supporting checks and figure export | `bias_test_console.txt`, `damper_console.txt` |

**Plant results**

| File | Contents |
|---|---|
| `master_E_cosim_map_1us.csv` | **The 34-point loss map the paper reports**: 1 µs, corrected controller |
| `master_E_cosim_map_5us_asbuilt.csv` | The same sweep at 5 µs with the as-built controller. Superseded; kept for the comparison in Section 6.1 |
| `convergence_below1us.csv` | Efficiency and distortion at 1, 0.5 and 0.25 µs (Section 3.4) |
| `table5_plant_averages_1us.csv` | Table 5: PV, DC-link and AC power, stage efficiencies, distortion |
| `master_A_weakgrid_midday_1us.csv` | Table 12: weak-grid midday sweep, SCR 0 to 2 |
| `master_B_weakgrid_gains_1us.csv` | Table 13: gain sets, original / scaled / scaled ×1.5 |
| `master_D_midday_noff_1us_corrected.csv` | Table 14: midday step with and without feed-forward |
| `battery_stage_300_1us_corrected.csv` | Table 11: battery stage at 300 W/m² |
| `tracker_steady_states_1us.csv` | Tracker steady states, 300 to 1000 W/m² |
| `harmonics_vs_irradiance_1us.csv` | Harmonic currents against irradiance |
| `master_A_weakgrid_midday.csv`, `master_B_weakgrid_gains.csv`, `master_D_midday_noff.csv` | The same sweeps at 5 µs with the as-built controller, kept for the Section 6.1 comparison |
| `item1_battery.csv`, `item1_battery_v2.csv`, `item2_weakgrid.csv`, `item2c_retune.csv`, `item2d_bandwidth.csv`, `item3_ramps.csv`, `item3_steady.csv` | Intermediate review runs |
| `figdata_battery_stage_300.csv`, `figdata_fig5_run_1000to600.csv`, `figdata_fig6a_iabc_1000.csv`, `fine_battery_fixed.txt` | The time series behind Figs. 5 to 8 |

### Which run produced which number

Every table in the paper now has a 1 µs file in this folder, so no reader has to work
back from a console log. The files ending `_1us` are what the paper reports; the ones
without are the earlier 5 µs as-built runs, kept only for the step comparison in
Section 6.1.

The 1 µs CSVs were extracted from the console logs of the runs that produced them —
`fine_reruns_console.txt` for Tables 5, 12 and 13, and `battery_fix_console.txt` for
Tables 11 and 14 and the loss map. Those runs printed their results to the diary
without writing tables, so the logs are the primary record and are deposited alongside.
Printed precision is preserved. As a check, the PV-path efficiencies in
`master_E_cosim_map_1us.csv` at zero battery power are 80.78, 91.17, 94.57 and 96.94 %
at 150, 300, 500 and 1000 W/m², which are the 80.8, 91.2, 94.6 and 96.9 % in §7.9.

One file is deliberately **not** at 1 µs: `loss_map_from_simulink.csv`, the
loading-versus-efficiency curve that `sim_review.py` reads for the re-costing in
Section 8.4. That re-costing was run with the 5 µs curve, and Section 8.4 quotes its
values (80.2 % and 96.7 %, port efficiencies 98.6 % and 98.9 %, 33 W idle loss)
accordingly. Section 7.9 reports the 1 µs map separately.

### A note on the port-to-port battery efficiency

The script that measured the battery stage port to port was not retained, and it is not
needed: the quantity falls out of the map. At 5 W/m² the array contributes about 5 W, so
the grid port sees the battery alone, and the zero-battery row isolates the inverter's
idle loss. On the 5 µs map that idle loss is 33 W and the port efficiencies are 98.6 % at
2.5 kW and 98.9 % at 5 kW; removing the idle loss leaves 99.7 % and 99.5 %. Those are the
figures Section 8.4 reports. The 1 µs corrected map gives 25 W, 99.0 % and 99.1 % at the
ports, and the same 99.7 % and 99.5 % once the idle loss is removed.

### data/

| File | Description | Source |
|---|---|---|
| `lahore_forecasts_test.csv` | Day-ahead irradiance for Lahore, 1 Aug 2025 to 5 Nov 2026: persistence, raw NWP, LightGBM, LSTM, and ERA5 as the truth | Open-Meteo Previous Runs and ERA5 archive |
| `islamabad_forecasts_test.csv` | The same for Islamabad, the sensitivity case | as above |
| `Metadata.csv` | PRECON household metadata: air conditioners, rooms, fans, connection type | PRECON [1] |
| `loss_map_from_simulink.csv` | The loading-versus-efficiency curve read by `sim_review.py` for the re-costing in Section 8.4. Derived from the **5 µs as-built** map, which is what that section quotes | This work, layer A |

The household load data are **not redistributed here**. PRECON is public under CC0;
download it from the link in reference [1] and place the per-house files in
`data/PRECON/`. The validation PV series is a public Kaggle dataset [2].

### results/

Each script writes one `*.csv` of per-home values and one `*_summary.txt` of printed
results.

**Read the file names carefully.** Files ending in `_lahore` are the primary case
reported in Sections 7 and 8. Files **without** that suffix are the earlier Islamabad
run, which the paper reports only in Section 7.4. The two are not interchangeable.

| File | Table or section |
|---|---|
| `precon_results_lahore.*`, `precon_summary_lahore.txt` | Tables 16, 20 |
| `precon_pvsize_results_lahore.*` | Section 7.3 |
| `precon_lorenz_results_lahore.*` | Tables 19, 21 and the charge at peak start |
| `precon_pr_results_lahore.*` | Table 21 |
| `precon_econ_all_lahore.csv`, `precon_econ_summary_lahore.txt` | Table 22 |
| `precon_gcdeg_results_lahore.*` | Table 23 |
| `mpc_precon_results.csv` | Table 18 (Islamabad) |
| `review_main.*` | Table 25 |
| `review_info.*` | Table 27 |
| `review_mpc.*` | Section 8.3 |
| `review_loss.txt` | Section 8.4 |
| `review_subhourly.txt` | Section 8.5 |
| `review_ageing.*` | Table 28 |
| `review_outage.*` | Table 29 |
| `review_gcmap.*` | Table 30 |
| `review_decmap.*` | Fig. 16 |
| `review_zeros.txt` | Zero-reading diagnostic, Section 8.7 |

### figures/

`Figure_1.pdf` to `Figure_16.pdf` are the figures exactly as they appear in the paper,
in the paper's own numbering. `Graphical_abstract.pdf` is the graphical abstract.

`make_figures_v3_final.py` writes the household figures under its own internal names;
the mapping to the paper is `F3 → Fig. 10`, `F4 → Fig. 11`, `F5 → Fig. 12`,
`F6 → Fig. 13`, `F7 → Fig. 15`, `F8 → Fig. 14`, `review_decmap → Fig. 16`.

---

## Reproducing the household results

Python 3.11 with `numpy`, `pandas`, `scipy`, `highspy`, `lightgbm`, `torch`,
`matplotlib`.

```bash
pip install -r requirements.txt
export FC_FILE=data/lahore_forecasts_test.csv      # PowerShell: $env:FC_FILE = "..."
python code/sim_precon.py                          # Sections 7.2, 7.6
python code/sim_precon_pvsize.py                   # Section 7.3
python code/precon_lorenz_all.py                   # Section 7.5
python code/precon_pr_sensitivity.py               # Section 7.6
python code/sim_precon_econ.py                     # Section 7.7
python code/precon_gridcharge_degradation.py       # Section 7.8
python code/sim_review.py                          # Section 8
python code/make_figures_v3_final.py               # Figures
```

`sim_review.py` reads `FC_FILE`; point it at the Islamabad file to reproduce the
sensitivity case. On Windows PowerShell use `$env:FC_FILE = "..."`; `set` does not work.

## Reproducing the plant results

MATLAB R2023a with Simulink and Simscape Electrical (Specialized Power Systems).
Open MATLAB in `matlab/`. To reproduce the paper, run `battery_fix.m` for the battery
results and the loss map, or `finestep_console.m` for the step-convergence results; both
start from `grid_inv_test_battery.slx` and switch it to 1 µs themselves. To work with the
paper's model directly, open `grid_inv_test_battery_1us_corrected.slx`. Both switch the model
to 1 µs, run, and **close the model without saving**, so the deposited `.slx` is never
modified. Expect about 90 minutes for `battery_fix.m` and 40 to 50 minutes for
`finestep_console.m`. Each writes its own console log.

Both scripts begin with a `cd` to the path they were written on. Change that line to
the folder holding the model before running.

## Key settings

| Setting | Value |
|---|---|
| Test period | 370 days from 1 November 2025, after 92 validation days |
| Homes | 31 of the 42 PRECON houses |
| PV | 4.96 kWp, system factor 0.80 (0.65 to 0.88 tested) |
| Battery | 10.24 kWh, 6 kW, round trip 0.84, minimum charge 10 % |
| Tariff | A-1 ToU: peak Rs 46.85, off-peak Rs 34.53, export Rs 8.13 per kWh |
| Peak window | 17:00–21:00 Nov–Mar, 18:00–23:00 Apr–Oct (±1 h tested) |
| Wear | Rs 9.5 per kWh discharged (Rs 15.6 in the sensitivity) |
| Annualisation | Calendar-month weighted (Section 8); 365/370 linear (Section 7) |
| Solver | HiGHS |

## Licence

Code, MATLAB scripts and the Simulink model: MIT.
Data files produced by this work and the result files: CC BY 4.0.
Third-party data keep their own licences.

## References

1. A. Nadeem and N. Arshad, "PRECON: Pakistan residential electricity consumption
   dataset", *Proc. 10th ACM Int. Conf. Future Energy Systems (e-Energy '19)*, 2019,
   pp. 52–57. doi:10.1145/3307772.3328317
2. Afroz, "Photovoltaic generation and load demand datasets", Kaggle, 2023, CC0.
