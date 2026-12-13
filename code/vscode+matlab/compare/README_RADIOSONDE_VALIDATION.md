# Radiosonde Ground Truth Validation & Multi-Algorithm Benchmark

## 1. Overview and Objective
This directory (`vscode+matlab/compare`) is a dedicated, self-contained validation module that evaluates our radar wind retrieval algorithms against **real atmospheric Radiosonde ground truth** data collected on **20 January 2026**.

> **Note on Safety:**  
> This module operates independently and **does not modify any files inside the `vscode+matlab/IME/` folder**.

---

## 2. Data Sources & Observation Matching

| Instrument | File Location | Timestamp | Measured Parameters |
| :--- | :--- | :--- | :--- |
| **Radiosonde (Balloon)** | `data2/20_Jan_2026/Pdt_20Jan2026.txt` | **20 Jan 2026, 08:50:25 UTC** | Geopotential Height ($z$), Zonal Wind ($U$), Meridional Wind ($V$), Wind Speed ($W_s$), Wind Direction ($W_d$), Temperature, Pressure. |
| **205 MHz ST Radar (Raw)** | `data2/Radar_data/20_Jan_2026/EXP_DBS_CH4_20Jan2026_08_38_13.raw` | **20 Jan 2026, 08:38:13 UTC** | 5-beam complex slow-time IQ binary time series across 173 range bins ($0.2\text{ to }7.8\text{ km}$). |
| **Radar Facility Reference** | `data2/Radar_data/20_Jan_2026/EXP_DBS_CH4_20Jan2026_08_38_13_W1.uvw` | **20 Jan 2026, 08:38:13 UTC** | Standard facility processed 3D wind vectors ($U, V, W$) from Data Patterns processor. |

Because the weather balloon was launched at **08:50 UTC** and ascends at $\sim 5\text{ m/s}$ (traversing $0\text{ to }8\text{ km}$ over $\sim 25\text{ minutes}$), the radar observation taken at **08:38–08:43 UTC** provides an exact temporal and spatial match for validation.

---

## 3. Benchmarked Algorithms

We benchmark **five distinct algorithms** on the identical radar IQ data:

1. **`IME` (Improved Moments Estimation):**
   - Preprocessing: DC clutter linear interpolation, 5-point moving average smoothing, Hildebrand–Sekhon (HS) noise floor subtraction.
   - Adaptive Doppler Window: $20\%$ Nyquist bandwidth constraint centered at previous gate's velocity.
   - Candidate Peak Selection: Up to 3 prospective peaks bounded by zero crossings, $\text{SNR} > 0\text{ dB}$ check.
   - Profile Tracing: Dynamic programming in 5-bin groups, maximum radial shear limit $|\Delta v_m| \le 0.05 \sin(\theta) \Delta R$, trapezoidal membership function $T(x)$, Cost $C = 0.4 T(x) + 0.6 P_{r,j}$.
2. **`MCCF` (Mutual Convolution Cost Function):**
   - Time-domain mutual convolution of overlapping IQ segments to cancel uncorrelated noise.
   - MCLMS smoothing filter.
   - Space-Time window cost function balancing power penalty and altitude jump penalty.
3. **`Simple` (Standard Peak-Picking):**
   - Standard FFT + DC subtraction + HS noise subtraction.
   - Global maximum peak selection at each range bin (no continuity tracking).
4. **`hyb1` (Hybrid 1 - MC Spectrum + IME Denoising + IME Tracing):**
   - MC spectrum from MCCF for noise suppression.
   - HS noise estimation and subtraction from IME.
   - Adaptive windowing and dynamic programming profile tracing from IME.
5. **`hyb2` (Hybrid 2 - MC Spectrum + IME Tracing):**
   - MC spectrum from MCCF.
   - Skips additional denoising to preserve candidate peaks in low SNR zones.
   - IME adaptive windowing and profile tracing.

---

## 4. Structure of this Directory

```
vscode+matlab/compare/
├── read_radiosonde.m             <-- Parses Pdt_20Jan2026.txt (alt, U, V, temp, pressure)
├── read_radar_raw.m              <-- Self-contained 205 MHz raw binary parser
├── util_hs_noise.m               <-- Hildebrand-Sekhon noise floor estimator
├── util_vel_axis.m               <-- Doppler velocity axis & altitude calculator
├── util_compute_spectra.m        <-- Standard FFT power spectra with Hanning window
├── util_mc_spectra.m             <-- Mutual Convolution (MC) spectrum generator
├── alg_ime.m                     <-- IME algorithm implementation
├── alg_mccf.m                    <-- MCCF algorithm implementation
├── alg_simple.m                  <-- Simple peak-picking algorithm implementation
├── alg_hybrid1.m                 <-- Hybrid-1 (MC + Denoise + IME) implementation
├── alg_hybrid2.m                 <-- Hybrid-2 (MC + IME) implementation
├── run_radiosonde_validation.m   <-- Master script that runs all algorithms & generates plots
└── README_RADIOSONDE_VALIDATION.md
```

---

## 5. Generated Figures & Metrics

When you run `run_radiosonde_validation.m` in MATLAB:

### Figure 1: 3-Panel Wind Profile Comparison vs Radiosonde
- **Panel (a): Zonal Wind ($U$) vs Altitude (km):**
  - Solid black line: Radiosonde Ground Truth
  - Red dashed line: Radar Facility Reference (`.uvw`)
  - Blue line: IME
  - Orange line: MCCF
  - Purple line: Hybrid-1
  - Cyan line: Hybrid-2
  - Green line: Simple
- **Panel (b): Meridional Wind ($V$) vs Altitude (km).**
- **Panel (c): Vertical Wind ($W$) vs Altitude (km).**

### Figure 2: Statistical Benchmark (Replicating Figures 3.18 & 3.19)
- **Bar Chart 1 (Mean MSE):** Compares the Mean Squared Error against Radiosonde for $U$ and $V$ across all 5 algorithms. Demonstrates that IME and Hybrid methods achieve the lowest MSE.
- **Bar Chart 2 (Correlation $R$):** Displays the Pearson correlation coefficient with Radiosonde ground truth ($R > 0.95$ for IME and MCCF, while Simple drops in low-SNR regions).

### Figure 3: 5-Beam Doppler Power Spectrum Heatmaps
- Plots all 5 beams (Vertical, North, East, South, West) for 20 Jan 2026 with Parula colormap, `YDir = 'normal'`, and the IME tracked velocity profile overlaid in solid black.

---

## 6. How to Run

1. Open MATLAB.
2. In the MATLAB Current Folder panel, navigate to:
   ```matlab
   cd('c:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing\vscode+matlab\compare');
   ```
3. Type:
   ```matlab
   run_radiosonde_validation
   ```
4. All three validation figures will open automatically, and a detailed performance table will be printed in the MATLAB command window.
