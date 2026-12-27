# Frequency-constrained unit commitment on ACTIVSg2000 with 2025 ERCOT data

Preliminary study by Pelumi Peter Aluko-Olokun (SMIEEE, MIET), Sheffield, United Kingdom.

This repository tests frequency-constrained unit commitment (FCUC) with synthetic inertia from wind on the ACTIVSg2000 synthetic Texas grid. Hourly ERCOT demand, wind and solar for three days in spring 2025 come from the U.S. EIA Hourly Electric Grid Monitor (EIA-930).

## Contents

| Path | What it is |
| --- | --- |
| `fcuc_activsg2000_ercot.ipynb` | The model and all runs, written for Google Colab |
| `fcuc_ercot.py` | The same model and runs as a Python script |
| `data/ercot_2025-*.csv` | Hourly ERCOT demand, wind and solar (MW, before scaling) for 6 March, 5 April and 7 April 2025 |
| `results/*_scenarioA_results.csv` | Results with primary reserve on synchronous units |
| `results/*_scenarioB_results.csv` | Results with only 1,400 MW of reserve on synchronous units |
| `results/*_hourly.csv` | Hour-by-hour commitment, inertia and curtailment |
| `results_v1.1/*_events_results.csv` | v1.1: daily results for 48 cases checked against three events |
| `results_v1.1/*_events_hourly.csv` | v1.1: hour-by-hour size, inertia needed and RoCoF for each event |
| `results_v1.1/*_freq_results.csv`, `*_freq_hourly.csv` | v1.1: 30 cases with four events, including a 3,800 MW load loss |
| `results_v1.1/frequency_response.csv` | v1.1: lowest or highest frequency, initial RoCoF and frequency at 30 s for every case, hour and event |
| `freq_response.py` | v1.1: aggregate frequency response model for every hour and event |
| `make_charts.py`, `charts/1_*.png` to `charts/3_*.png` | v1.1: hour-by-hour and summary charts for the event cases |
| `make_charts_frequency.py`, `charts/4_*.png` to `charts/6_*.png` | v1.1: frequency trajectories, hourly lowest frequency and the cost of the 3,800 MW case |
| `fcuc_activsg2000_ercot_v1.1.ipynb` | v1.1: self-contained Colab notebook (code and data inside, nothing to upload) |
| `make_notebook.py` | Builds the v1.1 notebook from the files above |
| `fcuc_v12.py` | v1.2: scheduling model with the full fuel curve, start-up costs, minimum run times, ramps, battery fast response and the frequency rule |
| `freq_v12.py` | v1.2: frequency model with a battery step, the check against measured ERCOT events, and the check of every schedule |
| `sensitivity_v12.py` | v1.2: reruns key cases with other start-up and run-time assumptions |
| `make_charts_v12.py`, `charts/7_*.png` to `charts/10_*.png` | v1.2: charts |
| `data/unit_classes.csv` | v1.2: start-up costs, minimum times and ramps by unit class, from RTS-GMLC |
| `data/frequency_rule.json` | v1.2: the linear frequency rule fitted to the frequency model |
| `data/ercot_events.csv` | v1.2: 44 measured ERCOT frequency events, March 2022 to July 2023 |
| `data/ercot_event_sources.csv` | v1.2: the ERCOT report each event comes from, with its address |
| `results_v1.2/*_results.csv`, `*_hourly.csv` | v1.2: daily and hour-by-hour results for 23 cases a day |
| `results_v1.2/frequency_check.csv`, `frequency_hourly.csv` | v1.2: lowest simulated frequency for every schedule and hour |
| `results_v1.2/measured_events.csv`, `odessa_2022.csv` | v1.2: model against measured events |
| `results_v1.2/sensitivity.csv` | v1.2: sensitivity runs |
| `fcuc_activsg2000_ercot_v1.2.ipynb`, `make_notebook_v12.py` | v1.2: self-contained Colab notebook, and the script that builds it |

## Parameters

Frequency limits follow ERCOT's published criteria: a 2,750 MW largest loss (the two South Texas Project units), critical inertia of 100 GW·s, a control-room action level of 105 GW·s and an alarm level of 120 GW·s. Inertia constants (coal 4.0 s, gas 3.5 s, nuclear 4.1 s, hydro 2.5 s) sit within ERCOT's ranges by unit type. Scenario A holds 2,750 MW of primary reserve on synchronous units at up to 10% of each rating, a calibration that keeps the model's minimum inertia near the lowest values ERCOT recorded from 2013 to 2019, about 130 GW·s. Scenario B holds 1,400 MW at up to 20% per unit, ERCOT's figures for conventional generation.

## How to run

Colab: open the notebook, run all cells, and upload the three files in `data/` when asked. A full run takes roughly 20 to 40 minutes.

Locally: `pip install highspy numpy pandas`, then `python fcuc_ercot.py`. The script downloads the ACTIVSg2000 case from MATPOWER and writes to `results/`.

## Main results

Scenario A: the lowest inertia under conventional scheduling was 126.5 GW·s (6 March), 129.0 GW·s (5 April) and 128.3 GW·s (7 April), above all three ERCOT levels, so the inertia constraint changed nothing.

Scenario B: conventional scheduling fell to 37.7, 71.3 and 60.6 GW·s. Holding 100 GW·s with synchronous units alone added 16.8%, 4.2% and 1.6% to daily cost. Emulated inertia of 4 s from wind removed the increase on 6 March and 5 April and about half of it on 7 April, a low-wind day. The model has no minimum run times or start-up costs, so these increases are overstated: version 1.2 below gives 3.9%, 1.6% and 0.0%. See the technical note for the full discussion.

## v1.1: several events every hour, and frequency response

Version 1.1 works in scenario B with ERCOT's critical inertia of 100 GW·s. It checks every hour against four events instead of one, and simulates the first 30 seconds of system frequency after each event in each hour.

| Event | Size | Basis |
| --- | --- | --- |
| E1 generator trip | 2,750 MW | ERCOT's resource contingency (the two South Texas Project units) |
| E2 fault with inverter ride-through failure | 1,354 MW (largest single unit) plus a share of wind and solar output that fails to ride through; tripped wind also loses its emulated inertia | The June 2022 Odessa disturbance in ERCOT lost 2,560 MW, including 1,709 MW of solar from 14 sites. The share is a sensitivity: 0%, 5%, 10% and 15% |
| E3 sudden load loss | 1,500 MW | Data-centre load loss in Virginia, July 2024 (NERC incident review, January 2025) |
| E4 large load loss | 3,800 MW | Data-centre load loss in Virginia, July 2026 (NERC, October 2026) |

Each event must keep the initial RoCoF no higher than the 2,750 MW loss would give at 100 GW·s (0.825 Hz/s), so the inertia needed scales with the event's size. In this aggregate frequency model, a sudden load increase acts like a generator trip of the same size, so it is covered by E1.

**Frequency response.** `freq_response.py` simulates the first 30 seconds of system frequency after every event in every hour, with one swing equation for the whole grid. It includes the schedule's inertia (synchronous plus emulated inertia from wind that stays connected), governor response from committed units (5% droop, capped at their scheduled reserve), 1,400 MW of load resources that trip at 59.7 Hz and respond fully within 0.5 s, and load damping. One parameter, the governor lag, is calibrated so that a 2,750 MW loss at ERCOT's critical inertia of 100 GW·s just reaches 59.3 Hz, the first load-shedding stage; it came out at 1.85 s. Load shedding is flagged, not simulated.

Run the event study with `python fcuc_ercot.py --events` (48 cases), then `python make_charts.py`. Run the frequency study with `python fcuc_ercot.py --frequency` (30 cases, about an hour), then `python make_charts_frequency.py`. Or open the v1.1 notebook in Colab; its quick mode runs one day of the frequency study in about 5 minutes. The original notebook still runs version 1.0.

### Main results: three events, 48 cases

- With full ride-through (0%) or 5%, the 2,750 MW generator trip still sets the inertia needed in nearly every hour, and costs match version 1.0.
- At 10%, the fault event sets the inertia needed in every hour on the two windy days and in 11 hours on the sunny day. Holding it with synchronous units alone added 43.9%, 12.8% and 5.0% to daily cost over conventional scheduling. Emulated inertia of 4 s from wind cut this to 7.4%, 0.5% and 3.7%.
- At 15%, the model curtails wind and solar to keep the event small, and costs rise further.
- E3 never sets the requirement at 1,500 MW, and at least 8,215 MW of fast downward response (thermal headroom plus inverter curtailment) was available in every hour.
- Conventional scheduling fell short of the generator-trip requirement in 24, 24 and 10 hours of the three days.

### Main results: frequency response and the 3,800 MW load loss, 30 cases

- Conventional scheduling would reach 59.3 Hz after a 2,750 MW trip in 24, 24 and 10 hours of the three days. The lowest frequency was 58.80 Hz on 6 March.
- Holding exactly 100 GW·s keeps frequency at the edge, between 59.28 and 59.46 Hz, as the calibration intends. With 4 s of emulated inertia from wind the windy days stayed at or above 59.31 Hz.
- Emulated inertia replaces inertia but not governor response. On 7 April, with little wind, schedules holding 100 GW·s with fewer synchronous units still touched 59.29 Hz in 7 hours.
- A fault in which 10% of wind and solar output trips cannot be covered by inertia alone. Schedules that meet the RoCoF rule above still fell to between 58.80 and 59.02 Hz, because losses of up to about 4,300 MW exceed the governor reserve plus load resources available. Covering it needs more fast response as well as more inertia.
- A 3,800 MW load loss gives an initial RoCoF of up to 3.0 Hz/s under conventional scheduling. Holding it to 0.825 Hz/s with synchronous units alone added 46.9%, 17.4% and 6.1% to daily cost; 4 s of emulated inertia cut this to 1.7%, 0.0% and 4.4%. Peak frequency stayed between 60.5 and 61.0 Hz.

Limits: the model treats the grid as a single frequency, so it cannot show faults at particular locations, line outages, or how close an event is to the inverters that provide synthetic inertia. Those need dynamic simulation on the full ACTIVSg2000 network, which is the next stage. Two of the 48 event cases stopped at the 15-minute time limit with optimality gaps of 0.10% and 0.13% against a 0.1% target, as did two of the 30 frequency cases (6 March, 10% trip, 4 s), with gaps of 0.15% and 0.13%. The model has no minimum run times or start-up costs, so cost increases are likely overstated.

Limits of the frequency model: one bus and one aggregate governor; the lag is calibrated rather than measured; droop, deadband (0.017 Hz), load damping (1% per 1%) and 1,400 MW of load resources are typical values, not ERCOT data; battery fast frequency response is not modelled separately.

## v1.2: full unit costs, battery response and a test against measured events

**Read this before using the v1.1 cost figures.** Version 1.1 left out the squared term of each unit's fuel curve and had no start-up costs or minimum run times. With all of them included, the extra cost of holding 100 GW·s with synchronous units alone falls from 16.8%, 4.2% and 1.6% to 3.9%, 1.6% and 0.0% on the three days. The 6 March figure depends on the start-up data: it ranges from 2.6% to 8.2% in the sensitivity runs. Version 1.1 also said that a 3,800 MW load loss is a rate-of-change risk and not an over-frequency risk. That was wrong: ERCOT treats 60.4 Hz as the point where cascading outages become possible, and the modelled peak was above it in every case.

What version 1.2 adds:

- **Full unit costs.** The quadratic fuel curve in the case file, plus warm-start fuel cost, minimum up and down times and ramp limits taken from the RTS-GMLC data set by unit type and size. The day is cyclic: hour 0 follows hour 23. Two hydro units with zero output no longer count towards inertia.
- **Battery fast frequency response (FFR).** A step at 59.85 Hz, full within 0.25 s, as in ERCOT's FFR service. ERCOT caps FFR at 450 MW, so cases are run with no battery, up to 450 MW, and as much as needed. Battery payments are not in the costs.
- **A frequency rule.** Instead of scaling inertia with the size of the event, the scheduler holds the fault event at or above 59.3 Hz directly, trading inertia, governor reserve, battery response and curtailment. The rule is eight linear planes fitted to 6,000 runs of the frequency model.
- **A test against measured events.** The frequency model, with nothing refitted, is compared with 44 ERCOT events from March 2022 to July 2023 and with Odessa, 4 June 2022.

Run `python fcuc_v12.py`, then `python freq_v12.py`, `python sensitivity_v12.py` and `python make_charts_v12.py`. The scripts expect `case_ACTIVSg2000.m` from MATPOWER in the same folder. The v1.2 notebook in Colab downloads it, and its quick mode runs one day.

### Main results

Extra daily cost against conventional scheduling, with all unit costs. The fault loses 1,354 MW plus 10% of wind and solar output.

| What the schedule holds | 6 March | 5 April | 7 April | Lowest frequency after the fault |
| --- | --- | --- | --- | --- |
| Generator trip only (100 GW·s) | 3.9% | 1.6% | 0.0% | 57.67 Hz |
| Trip and fault, v1.1 rule (more inertia only) | 30.1% | 12.3% | 0.1% | 59.00 Hz |
| Trip and fault at 59.3 Hz, no battery | 23.5% | 8.4% | 0.0% | 59.30 Hz |
| Trip and fault at 59.3 Hz, battery up to 450 MW | 13.6% | 3.2% | 0.0% | 59.30 Hz |
| Trip and fault at 59.3 Hz, battery as needed | 3.9% | 1.6% | 0.0% | 59.30 Hz |

- With batteries as needed, covering the fault costs no more than covering the generator trip alone. That takes up to 1,346 MW on 6 March, 976 MW on 5 April and none on 7 April: three times ERCOT's cap on the windiest day.
- With 4 s of emulated inertia from wind and up to 450 MW of battery response, the fault costs 1.0%, 0.0% and 0.0%.
- Conventional scheduling with full unit costs keeps more plant online. It falls below 100 GW·s in 24, 24 and 0 hours (24, 24 and 10 in v1.1), and its lowest inertia is 68.2, 90.7 and 125.5 GW·s.
- **Sensitivity.** Halving start-up costs raises the 6 March figures to 8.2% (generator trip) and 18.0% (fault, battery up to 450 MW, no emulated inertia). Removing minimum run times, or treating every gas unit as a small turbine, changes them by at most 1.4 points.
- **Model against measurement.** On the 44 smaller events the mean absolute error is 0.018 Hz, about a fifth of the average fall of 0.093 Hz, and the model shows too small a fall in 36 of them. Inertia in these events was 130 to 387 GW·s, so none of them tests the model at 100 GW·s. On Odessa, with the inertia ERCOT reported (311 GW·s), it shows too large a fall: a low of 59.61 Hz against 59.70 Hz measured.
- **Battery check.** With 450 MW of FFR in place of load resources, the model's critical inertia falls from 100 to 87.9 GW·s. ERCOT's own figure is 88 GW·s.

Limits: one bus and one frequency; three days; unit data borrowed from RTS-GMLC by type and size; warm-start fuel only, with no wear cost; battery energy limits and payments not modelled; emulated inertia from wind only. The over-frequency side of the model gives higher peaks than ERCOT's study, so its peaks should not be quoted as forecasts.

## Changelog

- 1.2.0 (27 December 2026): corrects the fuel cost curve and the reading of large load losses; adds start-up costs, minimum run times and ramps, battery fast response, a direct frequency rule, a test against measured ERCOT events, sensitivity runs and a new notebook.
- 1.1.0 (24 December 2026): checks every hour against a generator trip, a fault with inverter ride-through failure, and data-centre load losses of 1,500 MW and 3,800 MW; adds a frequency response model for every hour and event, charts, and a self-contained Colab notebook.
- 1.0.0 (16 December 2026): first release.

## Data sources

- ACTIVSg2000: A. B. Birchfield, T. Xu, K. M. Gegner, K. S. Shetye and T. J. Overbye, "Grid structural characteristics as validation criteria for synthetic networks," IEEE Transactions on Power Systems, vol. 32, no. 4, pp. 3258-3265, 2017, doi: 10.1109/TPWRS.2016.2616385. The case file is not redistributed here; the notebook downloads it from MATPOWER.
- ERCOT hourly data: U.S. Energy Information Administration, Hourly Electric Grid Monitor (EIA-930), respondent ERCO, local time.
- Odessa 2022: ERCOT, "2022 Odessa Disturbance Update", IBRTF meeting, 13 September 2022; NERC and Texas RE, "2022 Odessa Disturbance", December 2022.
- Data-centre load loss: NERC, "Incident Review: Considering Simultaneous Voltage-Sensitive Load Reductions", January 2025.
- 3,800 MW load loss, July 2026: M. Lauby (NERC), "Reliability impacts and risks with large load integration", FERC/NRC joint meeting, 22 October 2026.
- Load resources on under-frequency relays trip at 59.7 Hz with full response in 30 cycles: P. Du (ERCOT) et al., "Stability impact of providing frequency response from IBRs in lower inertia regions", ESIG, 26 October 2022.
- 59.4 Hz nadir criterion: GE and ERCOT, RRS-PFR study stakeholder presentation, March 2024.

- RTS-GMLC: C. Barrows et al., "The IEEE Reliability Test System: a proposed 2019 update," IEEE Transactions on Power Systems, vol. 35, no. 1, 2020, doi: 10.1109/TPWRS.2019.2925557. Data: github.com/GridMod/RTS-GMLC, `gen.csv`.
- Measured events: the frequency events tables in 11 ERCOT Monthly Operations Reports: March, April and June to November 2022, and May to July 2023 (addresses in `data/ercot_event_sources.csv`). The 44 events are every event in those tables where frequency fell, apart from Odessa, which is tested on its own. Three events where frequency rose are left out.
- Odessa 2022: inertia, load, loss and measured frequency from the ERCOT Monthly Operations Report for June 2022; generator reserve, load resources and time to the lowest point from NERC and Texas RE, "2022 Odessa Disturbance", December 2022.
- FFR settings, 450 MW cap and 88 GW·s: N. Mago (ERCOT), "ERCOT's experience: frequency response performance", U.S. Department of Energy i2X FIRST meeting, 26 November 2024; ERCOT, Item 15, Board of Directors, September 2025.
- 60.4 Hz and the 3,200 MW load-loss limit: P. Gravois (ERCOT), "QSA results and large load IROL mitigation plans", Large Load Working Group, 17 September 2026.

## Related work

A. O. Olasoji, D. T. O. Oyedokun, A. V. Adebayo, M. Rajabdorri, J. E. Sierra-Aguillar, A. Ajayi-Obey and P. P. Aluko-Olokun, "Co-optimizing synthetic and synchronous inertia in frequency-constrained unit commitment: a case study on La Palma," 2026 IEEE Texas Power and Energy Conference (TPEC), doi: 10.1109/TPEC67884.2026.11513199.

## Licence

Code is released under the MIT licence. Data and results files are released under CC BY 4.0.
