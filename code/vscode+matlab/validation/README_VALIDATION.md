# Dedicated IME Radiosonde Validation Pipeline

This directory provides an independent, modular validation suite for the **IME (Improved Moments Estimation)** algorithm benchmarked directly against real **Radiosonde (weather balloon) ground truth**.

---

## 1. Physical Time Synchronization Rationale

To make a scientifically valid comparison, the radar dataset and radiosonde ascent must coincide in time and space.

### Ground Truth: Radiosonde Flight (`data2/20_Jan_2026/Pdt_20Jan2026.txt`)
* **File Header Timestamp:** `08:50:25 UTC`
* **Local Indian Standard Time (IST):** 
  $$\text{IST} = \text{UTC} + 5:30 = 08:50:25 + 5:30 = \mathbf{14:20:25\text{ IST}}\ (2:20\text{ PM})$$
* **Balloon Ascent Dynamics:** The balloon rises at roughly $5\text{ m/s}$, taking ~25 minutes to cross the troposphere ($0.3\text{ to }8\text{ km}$) and reaches its maximum burst height ($23.8\text{ km}$) after ~83 minutes.

### Radar Raw Dataset: `EXP_DBS_CH4_20Jan2026_14_16_39.raw`
* **File Timestamp:** `14:16:39 IST` (3.5 minutes prior to balloon launch).
* **Observation Mode:** Full 5-beam Doppler Beam Swinging (DBS) dwell cycle.
* **Why this file:** 
  1. A radar dwell sequence takes several minutes across all 5 beams, directly coinciding with the balloon ascending through the lowest 8 km of the troposphere.
  2. The candidate file `14_22_11` only contains partial single-beam moment records (`Beam2` and `Beam4` `.mmts` files) and **no `.raw` binary file exists for it**. `EXP_DBS_CH4_20Jan2026_14_16_39.raw` is the exact, complete 5-beam raw file closest to the balloon flight window.

---

## 2. Structure of this Directory

* **`run_ime_validation.m`**: The standalone master script.
  * Adds `../IME` to the MATLAB path to execute the core IME functions (`read_raw_data_205mhz.m`, `ime_calculate_dbs.m`).
  * Loads and filters the radiosonde balloon ascent data.
  * Projects Radiosonde $U, V$ winds into radial line-of-sight velocities for all 5 radar beams.
  * Plots 5-Beam Doppler power heatmaps with overlaid IME and Radiosonde profiles.
  * Plots 3D wind velocity profiles ($U, V, W$) with quantitative MSE and correlation metrics.
  * Exports high-resolution figures (`.png`).
* **`fig_ime_spectra_radiosonde.png`**: 5-Beam Doppler spectra heatmaps showing tracked IME peaks (solid black) vs Radiosonde projection (dashed red).
* **`fig_ime_wind_profiles_radiosonde.png`**: $U, V, W$ wind profiles with error metrics.

---

## 3. How to Run in MATLAB

Open MATLAB, navigate to this folder, and run:
```matlab
cd('c:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing\vscode+matlab\validation');
run_ime_validation
```

Or from the command line:
```bash
matlab -batch "run_ime_validation"
```
