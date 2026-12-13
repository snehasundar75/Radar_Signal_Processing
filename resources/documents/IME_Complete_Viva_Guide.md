# Comprehensive Viva & Presentation Guide: Improved Moments Estimation (IME) Pipeline

> **Document Purpose:**  
> This guide is an exhaustive, textbook-grade manual explaining every stage of the **Improved Moments Estimation (IME)** radar signal processing algorithm. It is structured specifically for project viva defense, technical interviews, and final presentations.
>
> **Scope:** Covers physical principles, signal processing theory, mathematical derivations, step-by-step code execution flow, data structures, and standard defense questions.

---

# Table of Contents
1. [Module 1: Data Preprocessing Pipeline (Step A In-Depth)](#module-1-data-preprocessing-pipeline-step-a-in-depth)
   - [1.1 Physical Artifacts in Raw Atmospheric Spectra](#11-physical-artifacts-in-raw-atmospheric-spectra)
   - [1.2 Ground Clutter Identification & Interpolation](#12-ground-clutter-identification--interpolation)
   - [1.3 Spectral Smoothing (5-Point Moving Average)](#13-spectral-smoothing-5-point-moving-average)
   - [1.4 Hildebrand–Sekhon (HS) Noise Estimation Theory & Math](#14-hildebrandsekhon-hs-noise-estimation-theory--math)
   - [1.5 Noise Subtraction and Non-Linear Clamping](#15-noise-subtraction-and-non-linear-clamping)
2. [Module 2: Complete Mathematical Theory & Core Equations](#module-2-complete-mathematical-theory--core-equations)
   - [2.1 Doppler Velocity Mapping & Meteorological Sign Conventions](#21-doppler-velocity-mapping--meteorological-sign-conventions)
   - [2.2 Doppler Spectral Moments ($M_0, M_1, M_2$) & SNR](#22-doppler-spectral-moments-m_0-m_1-m_2--snr)
   - [2.3 Adaptive Doppler Search Window Constraint](#23-adaptive-doppler-search-window-constraint)
   - [2.4 Radial Wind Shear Bound & Trapezoidal Membership Function](#24-radial-wind-shear-bound--trapezoidal-membership-function)
   - [2.5 Candidate Link Cost Formulation](#25-candidate-link-cost-formulation)
   - [2.6 Doppler Beam Swinging (DBS) 3D Wind Synthesis](#26-doppler-beam-swinging-dbs-3d-wind-synthesis)
3. [Module 3: Code Execution Lifecycle (`IME_main.m` to Completion)](#module-3-code-execution-lifecycle-ime_mainm-to-completion)
   - [3.1 High-Level Architecture Flowchart](#31-high-level-architecture-flowchart)
   - [3.2 Stage 1: Raw Binary Parsing (`read_raw_data_205mhz.m`)](#32-stage-1-raw-binary-parsing-read_raw_data_205mhzm)
   - [3.3 Stage 2: Orchestration & Spectrum Generation (`ime_calculate_dbs.m` & `ime_compute_spectra.m`)](#33-stage-2-orchestration--spectrum-generation-ime_calculate_dbsm--ime_compute_spectram)
   - [3.4 Stage 3: Doppler Axis Computation (`calculate_velocity_axis.m`)](#34-stage-3-doppler-axis-computation-calculate_velocity_axism)
   - [3.5 Stage 4: Signal Preprocessing (`ime_preprocess.m` & `HS_noise_estimate.m`)](#35-stage-4-signal-preprocessing-ime_preprocessm--hs_noise_estimatem)
   - [3.6 Stage 5: Adaptive Windowing & Peak Picking (`ime_adaptive_windows.m`)](#36-stage-5-adaptive-windowing--peak-picking-ime_adaptive_windowsm)
   - [3.7 Stage 6: Dynamic Programming Profile Tracing (`ime_profile_tracing.m`)](#37-stage-6-dynamic-programming-profile-tracing-ime_profile_tracingm)
   - [3.8 Stage 7: Beam Matching, DBS Inversion & Reference Overlay](#38-stage-7-beam-matching-dbs-inversion--reference-overlay)
   - [3.9 Stage 8: Visualization Rendering (`ime_plot_results.m` & `ime_report.m`)](#39-stage-8-visualization-rendering-ime_plot_resultsm--ime_reportm)
4. [Module 4: Viva Defense Guide (Examiner Q&A)](#module-4-viva-defense-guide-examiner-qa)

---

# Module 1: Data Preprocessing Pipeline (Step A In-Depth)

Atmospheric echoes detected by VHF Stratosphere-Troposphere (ST) wind profilers (such as the 205 MHz facility at CUSAT) are inherently weak. Before attempting to identify wind velocity peaks, raw Doppler power spectra must undergo rigorous conditioning in `ime_preprocess.m`.

```
Raw Doppler Spectrum
       │
       ▼
[1. DC Ground Clutter Removal]  ──► Replaces center bins with baseline interpolation
       │
       ▼
[2. Spectral Smoothing]         ──► 5-point moving average suppresses Gaussian noise variance
       │
       ▼
[3. Hildebrand-Sekhon Estim.]   ──► Statistically sorts samples to find true white noise floor
       │
       ▼
[4. Noise Subtraction]          ──► Subtracts noise level and clamps negative values to 0
       │
       ▼
Clean Power Spectrum (Pclean)
```

---

### 1.1 Physical Artifacts in Raw Atmospheric Spectra

Raw spectra contain three primary sources of corruption:
1. **Direct-Current (DC) Bias & Ground Clutter:** Stationary reflectors (trees, buildings, terrain sidelobes) reflect power with **zero Doppler shift ($f_d = 0\text{ Hz}$)**. Additionally, analog-to-digital converter (ADC) DC offsets concentrate massive artificial power at the center frequency bin. This clutter can be $30\text{ to }60\text{ dB}$ stronger than the true atmospheric signal, completely blinding automated peak finders.
2. **Thermal & Cosmic White Noise:** Receiver component temperature ($k_B T_{\text{sys}} B$) and sky background generate uniform white noise across all Doppler frequencies.
3. **Statistical Noise Variance:** Because radar power spectra are computed via finite-length FFTs, noise fluctuates around its mean. A single random noise spike can be mistaken for an atmospheric echo if not smoothed.

---

### 1.2 Ground Clutter Identification & Interpolation

Ground clutter appears strictly at zero Doppler velocity. Because our spectrum is centered using `fftshift`, the DC component is located at:

$$\text{dc\_idx} = \left\lfloor \frac{N_{\text{FFT}}}{2} \right\rfloor + 1$$

For $N_{\text{FFT}} = 1024$, $\text{dc\_idx} = 513$.

#### Algorithm Implementation:
Instead of setting the DC bin to zero (which creates artificial sharp edges and negative spectral steps), `ime_preprocess.m` removes the DC bin and its immediate neighbors ($\pm 1$ bin) and performs **linear boundary interpolation**:

```matlab
left_val  = spec_r(dc_idx - 2);
right_val = spec_r(dc_idx + 2);
avg_val   = (left_val + right_val) / 2;

spec_r((dc_idx - 1) : (dc_idx + 1)) = avg_val;
```

**Why this matters for Viva:**
- **Q:** *Why not use a high-pass filter in the time domain?*
- **A:** Time-domain filtering removes very slow winds (near $0\text{ m/s}$), creating a blind zone. Spectral interpolation removes only the stationary clutter peak while preserving real atmospheric echoes that happen to have near-zero radial velocities.

---

### 1.3 Spectral Smoothing (5-Point Moving Average)

Atmospheric wind echoes represent turbulent bulk motion that spans multiple Doppler bins (typically $1.5\text{ to }3.5\text{ m/s}$ broad). In contrast, white noise spikes are point-to-point random fluctuations that occur bin-by-bin.

`ime_preprocess.m` applies a 5-point moving average filter along the velocity dimension:

$$P_{\text{smooth}}(k) = \frac{1}{5} \sum_{i=-2}^{+2} P(k + i)$$

```matlab
spec_r = movmean(spec_r, 5);
```

#### Signal Processing Impact:
1. **Variance Reduction:** Reduces noise variance by a factor of $\approx \sqrt{5} \approx 2.23$, smoothing random spikes.
2. **Peak Preservation:** Since the physical atmospheric Doppler width ($\sim 30\text{ to }50\text{ bins}$) is much wider than 5 bins, the moving average filter preserves the echo shape and does not artificially broaden the wind peak.

---

### 1.4 Hildebrand–Sekhon (HS) Noise Estimation Theory & Math

The Hildebrand–Sekhon (1974) algorithm (`HS_noise_estimate.m`) is an objective, non-parametric method for estimating the noise level of a Doppler spectrum without prior knowledge of the signal's location or strength.

#### Theoretical Foundation:
For a radar receiver measuring thermal Gaussian white noise, the power spectral density samples follow an exponential distribution (Chi-squared with 2 degrees of freedom). When $M$ independent spectra are incoherently integrated, the noise power distribution becomes a Gamma distribution with:

$$\frac{\sigma^2}{\mu^2} = \frac{1}{M}$$

Where:
- $\mu$ is the mean noise power.
- $\sigma^2$ is the variance of the noise power.
- $M$ is the number of incoherent integrations (`beam.m_sNumOfInCohIntegrations`).

#### Step-by-Step Algorithm:
1. **Sort Power Samples:** Sort all $N$ spectral points of the range bin in ascending order:
   $$A = \text{sort}(P(r, :)) = [A_1, A_2, \dots, A_N], \quad \text{where } A_1 \le A_2 \le \dots \le A_N$$
2. **Calculate Cumulative Running Mean:**
   $$P_n = \frac{1}{n} \sum_{i=1}^n A_i, \quad n = 1, 2, \dots, N$$
3. **Calculate Cumulative Running Variance:**
   $$Q_n = \frac{1}{n} \sum_{i=1}^n A_i^2 - P_n^2$$
4. **Evaluate the HS Test Criterion Ratio ($R_n$):**
   $$R_n = \frac{P_n^2}{M \cdot Q_n}$$
5. **Threshold Selection:**
   White noise satisfies $R_n > 1$. As soon as $n$ includes signal points (the wind echo), $Q_n$ surges rapidly because signal points are far larger than noise, causing $R_n$ to plummet below 1.
   
   The algorithm selects the largest index $k$ such that:
   $$k = \max(\{n \mid R_n > 1\})$$
   
   The estimated noise floor for that range bin is:
   $$\boxed{P_{\text{noise}}(r) = P_k = \frac{1}{k} \sum_{i=1}^k A_i}$$

---

### 1.5 Noise Subtraction and Non-Linear Clamping

Once the noise floor $P_{\text{noise}}(r)$ is known, it is subtracted from the smoothed spectrum:

$$P_{\text{sub}}(r, k) = P_{\text{smooth}}(r, k) - P_{\text{noise}}(r)$$

Because noise fluctuates randomly above and below its mean value $P_{\text{noise}}$, approximately $50\%$ of pure noise samples become negative after subtraction. Non-linear zero-clamping is applied:

$$P_{\text{clean}}(r, k) = \max(P_{\text{sub}}(r, k), \, 0)$$

```matlab
Pclean(r, :) = Pclean(r, :) - noise_level(r);
Pclean(Pclean < 0) = 0;
```

#### Why Clamping is Essential:
1. Spectral moments represent physical quantities: $M_0 = \int P(v) dv$ is power, which cannot be negative.
2. In subsequent steps, zero-crossing points ($P_{\text{clean}} = 0$) serve as the natural physical boundaries of prospective wind peaks.

---

# Module 2: Complete Mathematical Theory & Core Equations

---

### 2.1 Doppler Velocity Mapping & Meteorological Sign Conventions

The relationship between the transmitted radar frequency $f_c$, speed of light $c$, and wavelength $\lambda$ is:

$$\lambda = \frac{c}{f_c} = \frac{299,792,458\text{ m/s}}{205 \times 10^6\text{ Hz}} \approx 1.4624\text{ m}$$

When scatterers move with radial velocity $v_r$ relative to the radar, the received signal undergoes a Doppler frequency shift:

$$f_d = -\frac{2 v_r}{\lambda}$$

#### Meteorological Sign Convention:
- **Physics/Target Tracking Convention:** Positive velocity = moving toward the radar.
- **Meteorological Convention (used in this project):** **Positive velocity = motion away from the radar (upward/outflow)**; negative velocity = motion toward the radar (downward/inflow).

To enforce this meteorological standard, `calculate_velocity_axis.m` defines the velocity axis as:

$$\boxed{v(k) = -\frac{\lambda}{2} \cdot f_d(k)}$$

The effective sampling interval for the slow-time IQ sequence is:

$$\Delta t_{\text{eff}} = T_{\text{IPP}} \times N_{\text{coh}}$$

The maximum unambiguous Doppler frequency (Nyquist limit) and Nyquist velocity are:

$$f_{\text{Nyquist}} = \frac{1}{2 \Delta t_{\text{eff}}} \implies \boxed{V_{\max} = \frac{\lambda}{4 \Delta t_{\text{eff}}}}$$

The velocity axis is discretized into $N_{\text{FFT}}$ points spanning $[-V_{\max}, +V_{\max}]$:

$$\Delta v = \frac{2 V_{\max}}{N_{\text{FFT}}}$$

---

### 2.2 Doppler Spectral Moments ($M_0, M_1, M_2$) & SNR

Within an isolated peak region bounded by zero-crossings $[k_{\text{left}}, k_{\text{right}}]$, the three spectral moments are computed:

#### Zeroth Moment ($M_0$ — Total Signal Power):
$$M_0 = \sum_{k = k_{\text{left}}}^{k_{\text{right}}} P_{\text{clean}}(k)$$

#### First Moment ($M_1$ — Mean Doppler Radial Velocity):
$$M_1 = \bar{v}_r = \frac{\sum_{k = k_{\text{left}}}^{k_{\text{right}}} v(k) \cdot P_{\text{clean}}(k)}{M_0}$$
*(This is the power-weighted centroid velocity, which provides sub-bin precision far superior to simple maximum peak picking).*

#### Second Central Moment ($M_2$ — Velocity Variance / Spectral Width):
$$M_2 = \sigma_v^2 = \frac{\sum_{k = k_{\text{left}}}^{k_{\text{right}}} \big(v(k) - M_1\big)^2 \cdot P_{\text{clean}}(k)}{M_0}$$

$$\text{Doppler Spectral Width } \sigma_v = \sqrt{M_2}$$

#### Signal-to-Noise Ratio (SNR):
$$\text{SNR}_{\text{linear}} = \frac{M_0}{P_{\text{noise}} \cdot N_{\text{FFT}}}$$

$$\boxed{\text{SNR}_{\text{dB}} = 10 \log_{10}(\text{SNR}_{\text{linear}})}$$

The IME paper mandates an **acceptance threshold of $\text{SNR} > 0\text{ dB}$**. Any peak with $\text{SNR} \le 0\text{ dB}$ is rejected as thermal noise fluctuation.

---

### 2.3 Adaptive Doppler Search Window Constraint

Standard moment estimators search the entire velocity axis $[-V_{\max}, +V_{\max}]$, often latching onto random noise spikes or interference at high altitudes where the true atmospheric signal is weak.

IME restricts the search domain for range bin $r$ to an **Adaptive Doppler Window** centered around the velocity determined at the previous range bin $r-1$:

$$v_{\text{center}}(r) = \begin{cases} 
v_{\text{peak}}(1), & r = 1 \text{ (Global maximum in lowest gate)} \\ 
v_{\text{traced}}(r-1), & r > 1 
\end{cases}$$

#### Bandwidth Restriction:
Physical winds cannot accelerate arbitrarily across a single range gate ($\Delta R \approx 45\text{ m}$). The paper establishes that the window width must not exceed **20% of the total Nyquist bandwidth**:

$$\Delta V_{\text{total}} = V_{\max} - (-V_{\max}) = 2 V_{\max}$$

$$W_{\text{window}} = 0.20 \times \Delta V_{\text{total}} \implies \text{half\_width} = 0.10 \times \Delta V_{\text{total}}$$

$$\boxed{\Omega(r) = \big[v_{\text{center}}(r) - \text{half\_width}, \; v_{\text{center}}(r) + \text{half\_width}\big]}$$

Up to **3 candidate peaks** ($j \in \{1, 2, 3\}$) are extracted within $\Omega(r)$ in order of decreasing power.

---

### 2.4 Radial Wind Shear Bound & Trapezoidal Membership Function

To enforce vertical continuity between candidate peak $j$ at range gate $r+1$ and the chosen peak at range gate $r$, the algorithm bounds the maximum allowable radial velocity shear:

$$\boxed{|\Delta v_m| \le 0.05 \cdot \sin(\theta) \cdot \Delta R}$$

Where:
- $\theta$ is the off-zenith tilt angle ($10^\circ$ for oblique beams).
- $\Delta R$ is the range resolution ($45\text{ m}$).
- For vertical beams ($\theta = 0^\circ$), a physical safety threshold of $\Delta v_m = 0.5\text{ m/s}$ is applied to prevent division by zero.

#### Trapezoidal Membership Function $T(x)$:
Let the velocity change between connected candidates be $x = |v_{r+1, j} - v_r|$. The continuity score $T(x) \in [0, 1]$ is:

$$\boxed{T(x) = \begin{cases} 
1, & |x| \le \Delta v_m \\ 
\frac{2\Delta v_m - |x|}{\Delta v_m}, & \Delta v_m < |x| < 2\Delta v_m \\ 
0, & |x| \ge 2\Delta v_m 
\end{cases}}$$

```
   T(x)
    1.0 ┌──────────┐
        │          │ \
        │          │   \
        │          │     \
    0.0 ┴──────────┴──────┴────────► Velocity Difference |x|
        0      Δvm      2Δvm
```

---

### 2.5 Candidate Link Cost Formulation

The total cost $C$ of linking a candidate peak at gate $r+1$ to gate $r$ combines physical continuity with spectral confidence:

$$\boxed{C = w_1 \cdot T(x) + w_2 \cdot P_{r+1, j}}$$

Where:
- $w_1 = 0.4$ (Continuity weight).
- $w_2 = 0.6$ (SNR confidence weight). Note that $w_1 + w_2 = 1.0$.
- $P_{r+1, j}$ is the relative normalized SNR of candidate $j$ within range bin $r+1$:
  $$P_{r+1, j} = \frac{\text{SNR}_{r+1, j}}{\max_{k}(\text{SNR}_{r+1, k})}$$

**Why $w_2 > w_1$?**  
A strong atmospheric signal (high SNR) should be trusted even if it exhibits a localized shear, whereas a low-SNR peak must only be accepted if it perfectly matches the vertical path trajectory ($T(x) = 1$).

---

### 2.6 Doppler Beam Swinging (DBS) 3D Wind Synthesis

The radar operates in 5 beam directions:
1. **Vertical ($Z$):** $\phi = \text{any}, \theta = 0^\circ$
2. **North ($N$):** $\phi = 0^\circ, \theta = 10^\circ$
3. **East ($E$):** $\phi = 90^\circ, \theta = 10^\circ$
4. **South ($S$):** $\phi = 180^\circ, \theta = 10^\circ$
5. **West ($W$):** $\phi = 270^\circ, \theta = 10^\circ$

The projection of the 3D atmospheric wind vector $\vec{V} = (U, V, W)$ along a beam look-direction $(\phi, \theta)$ is:

$$v_r(\phi, \theta) = (U \sin\phi + V \cos\phi)\sin\theta + W \cos\theta$$

Evaluating for each beam:
$$\begin{aligned}
v_{r,N} &= +V \sin\theta + W \cos\theta \\
v_{r,S} &= -V \sin\theta + W \cos\theta \\
v_{r,E} &= +U \sin\theta + W \cos\theta \\
v_{r,W} &= -U \sin\theta + W \cos\theta \\
v_{r,V} &= W
\end{aligned}$$

#### Exact DBS Retrieval Equations (`ime_calculate_dbs.m`):
Taking opposing beam differences completely eliminates vertical wind contamination $W \cos\theta$:

$$\boxed{U(r) = \frac{v_{r,E}(r) - v_{r,W}(r)}{2 \sin\theta}} \quad \text{(Zonal / East-West Wind)}$$

$$\boxed{V(r) = \frac{v_{r,N}(r) - v_{r,S}(r)}{2 \sin\theta}} \quad \text{(Meridional / North-South Wind)}$$

$$\boxed{W(r) = v_{r,V}(r)} \quad \text{(Vertical Wind)}$$

For $\theta = 10^\circ$, $2\sin(10^\circ) \approx 0.3473$.

---

# Module 3: Code Execution Lifecycle (`IME_main.m` to Completion)

---

### 3.1 High-Level Architecture Flowchart

```
                 [ USER RUNS: IME_main.m ]
                             │
                             ▼
               [ read_raw_data_205mhz.m ]
               Reads .raw binary file (1024-byte headers)
               Outputs: Header array (RadarData205 objects)
                             │
                             ▼
                 [ ime_calculate_dbs.m ]
               Loop over Beams b = 1 to 5:
               ├── ime_compute_spectra.m       (FFT, Hanning, Incoh Avg)
               ├── calculate_velocity_axis.m   (v = -lambda * fd / 2)
               ├── ime_preprocess.m            (DC clutter, movmean 5)
               │   └── HS_noise_estimate.m     (Hildebrand-Sekhon floor)
               ├── ime_adaptive_windows.m      (20% window, 3 candidates)
               └── ime_profile_tracing.m       (DP in 5-bin groups, cost max)
                             │
                             ▼
               [ 3D Wind Synthesis (DBS) ]
               Identifies V, N, E, S, W via Az/Oz angles
               U = (E - W) / (2*sin(theta))
               V = (N - S) / (2*sin(theta))
               W = Vertical Beam
                             │
                             ▼
               [ Load Reference .uvw & .mmts ]
               Calibrates altitudes, converts legacy M1 (Hz -> m/s)
                             │
                             ▼
                 [ ime_plot_results.m ]
               Figure 1: 5-Beam Doppler Heatmaps + Traces
               Figure 2: U, V, W Profiles vs Reference
```

---

### 3.2 Stage 1: Raw Binary Parsing (`read_raw_data_205mhz.m`)

When `IME_main.m` starts, it passes `raw_filepath` to `read_raw_data_205mhz.m`.

#### What Happens Internally:
1. **Magic Number Check:** Inspects byte offset 120 to extract `beam_count` (5 beams). Rewinds to beginning.
2. **1024-Byte Header Unpacking:** For each beam, reads a 1024-byte struct containing radar parameters:
   - `m_sMagicNumber`: Must equal `369` (validates 205 MHz radar binary format).
   - `m_sNumOfRangeBins`: Number of range gates (e.g., 173).
   - `m_fBaudLength_us`: Pulse duration ($0.3\ \mu\text{s} \implies \Delta R = c\tau/2 \approx 45\text{ m}$).
   - `m_sNFFT`: FFT length (1024 points).
   - `m_sNumOfCohIntegrations`: Pulses integrated coherently before storage.
   - `m_sNumOfInCohIntegrations`: Number of spectral realizations ($M$).
   - `m_fAzimuth`: Beam azimuth angle ($0^\circ, 90^\circ, 180^\circ, 270^\circ$).
   - `m_fOffZenith`: Beam tilt angle ($0^\circ$ or $10^\circ$).
3. **IQ Time-Series Extraction:**
   - Reads `rawData = fread(fPtr, [2, dataBlockSize], 'int32')`.
   - The data is interleaved: Row 1 is Real (In-Phase $I$), Row 2 is Imaginary (Quadrature $Q$).
   - Forms complex matrix: `in_data = complex(rawData(1, :), rawData(2, :))`.
   - Reshapes into a 3D matrix:
     $$\text{BeamData} \in \mathbb{C}^{N_{\text{bins}} \times N_{\text{FFT}} \times M}$$
4. **Output:** An array of 5 `RadarData205` class instances (`Header(1:5)`).

---

### 3.3 Stage 2: Orchestration & Spectrum Generation (`ime_calculate_dbs.m` & `ime_compute_spectra.m`)

`IME_main.m` invokes:
```matlab
[u, v, w, V_radial, spectra_all, vel_axis, altitudes] = ime_calculate_dbs(Header);
```

For each beam $b \in \{1, \dots, 5\}$, it first calls `ime_compute_spectra.m`.

#### Spectrum Calculation (`ime_compute_spectra.m`):
```matlab
win = hanning(nfft);
for r = 1:num_bins
    for i = 1:num_incoh
        iq = squeeze(raw_iq(r, :, i));
        windowed_iq = iq(:) .* win;
        S = fftshift(fft(windowed_iq));
        power_S = abs(S).^2;
        spectra_raw(r, :) = spectra_raw(r, :) + power_S';
    end
end
beam.spectra = spectra_raw / num_incoh;
```
1. **Windowing:** Applies a Hanning window to suppress FFT sidelobe spectral leakage.
2. **Fourier Transform:** Computes 1024-point FFT along the slow-time dimension.
3. **Centering (`fftshift`):** Shifts $0\text{ Hz}$ DC to bin 513 so negative velocities are left and positive velocities are right.
4. **Power Computation & Incoherent Averaging:** Takes $|S|^2$ and averages over $M$ records.

---

### 3.4 Stage 3: Doppler Axis Computation (`calculate_velocity_axis.m`)

Maps discrete FFT bin indices $k \in \{1, \dots, 1024\}$ into physical radial velocities:

```matlab
delta_t = Header.m_fIntrPulsePeriod_us * 1e-6 * Header.m_sNumOfCohIntegrations;
fs = 1 / delta_t;
nfft = Header.m_sNFFT;
df = fs / nfft;
fd = (-nfft/2 : nfft/2 - 1) * df;
lambda = 299792458 / 205e6;
vel_axis = -lambda * fd / 2; % Meteorological sign convention
```

Output: A 1D array of 1024 velocity coordinates spanning $\approx [-24, +24]\text{ m/s}$.

---

### 3.5 Stage 4: Signal Preprocessing (`ime_preprocess.m` & `HS_noise_estimate.m`)

Processes the raw spectrum to isolate valid atmospheric backscatter:
1. **DC Clutter Interpolation:** Bins $[512, 513, 514]$ are replaced with $\frac{P(511) + P(515)}{2}$.
2. **Moving Average Filter:** Replaces each row with `movmean(spec_r, 5)`.
3. **Hildebrand–Sekhon Estimation:** Calls `HS_noise_estimate(Pclean, M)` to obtain $P_{\text{noise}}(r)$ for each of the 173 range bins.
4. **Noise Subtraction & Thresholding:** Subtracts noise floor and clamps negatives to zero:
   $$P_{\text{clean}} = \max(P - P_{\text{noise}}, \, 0)$$

---

### 3.6 Stage 5: Adaptive Windowing & Peak Picking (`ime_adaptive_windows.m`)

Iterates through range bins from bottom to top ($r = 1 \dots 173$):
1. **Window Centering:**
   - At $r = 1$: Finds global peak of $P_{\text{clean}}(1, :)$, sets $v_{\text{center}} = v(\text{peak})$.
   - At $r > 1$: Sets $v_{\text{center}} = v_{\text{previous}}$.
2. **Window Slicing:** Extracts subset of indices within:
   $$[v_{\text{center}} - \text{half\_width}, \; v_{\text{center}} + \text{half\_width}]$$
3. **Iterative Peak Extraction (up to 3 peaks):**
   - Finds local maximum in window.
   - Traces left and right until $P_{\text{clean}} \le 0$ to find boundaries.
   - Calculates $M_0$ (sum), $M_1$ (centroid velocity), and SNR.
   - If $\text{SNR} \le 0\text{ dB}$, drops peak and stops search.
   - Stores candidate: `newCandidate.velocity = mean_velocity; newCandidate.snr_db = snr_db;`
   - Zeroes out this peak region in the working window and repeats for up to 3 prospective peaks.

---

### 3.7 Stage 6: Dynamic Programming Profile Tracing (`ime_profile_tracing.m`)

Divides the 173 range bins into **groups of 5 bins** ($g = 1, 2, \dots$):
1. **Group Optimization:**
   - Uses Dynamic Programming (Viterbi-style forward pass) across the 5 bins.
   - Computes transition cost $C = 0.4 T(x) + 0.6 P_{r,j}$ for all allowable connections between candidate peaks in bin $k$ and bin $k+1$.
   - Enforces shear limit: If $|x| \ge 2\Delta v_m$, $T(x) = 0$.
2. **Path Selection:**
   - Finds the candidate sequence that maximizes cumulative path cost through the group.
   - Backtracks to extract the winning velocity for each bin in the group.
3. **Inter-Group Handover:**
   - The velocity at the top bin of group $g$ becomes the initial anchor velocity for group $g+1$.
   - Output: A continuous 1D velocity profile $V_{\text{radial}}(b, 1:173)$ with zero outlier jumps.

---

### 3.8 Stage 7: Beam Matching, DBS Inversion & Reference Overlay

Back in `ime_calculate_dbs.m`:
1. **Beam Direction Mapping:** Inspects azimuth (`m_fAzimuth`) and off-zenith (`m_fOffZenith`) to uniquely map beam indices to physical directions:
   - Zenith $\approx 0^\circ \implies \text{Vertical}$
   - Azimuth $\approx 0^\circ \implies \text{North}$
   - Azimuth $\approx 90^\circ \implies \text{East}$
   - Azimuth $\approx 180^\circ \implies \text{South}$
   - Azimuth $\approx 270^\circ \implies \text{West}$
2. **DBS Equations:**
   ```matlab
   theta = deg2rad(Header(idxN).m_fOffZenith);
   u = (V_radial(idxE, :) - V_radial(idxW, :)) ./ (2 * sin(theta));
   v = (V_radial(idxN, :) - V_radial(idxS, :)) ./ (2 * sin(theta));
   w = V_radial(idxV, :);
   ```
3. **Reference Data Loading (`IME_main.m` lines 18–67):**
   - Automatically locates the matching `.uvw` file and 5 `.mmts` files based on the `.raw` base filename.
   - Extracts reference $U, V, W$ profiles.
   - Reads legacy $M_1$ from `.mmts` files (stored in **Hertz**) and converts to $\text{m/s}$ with Doppler sign flip:
     $$V_{\text{ref}} = -\left(\frac{\lambda \cdot M_{1,\text{Hz}}}{2}\right)$$

---

### 3.9 Stage 8: Visualization Rendering (`ime_plot_results.m` & `ime_report.m`)

1. **`ime_plot_results.m`:**
   - **Figure 1 (5-Beam Heatmaps):** Plots Doppler velocity vs altitude (km) with `set(gca, 'YDir', 'normal')` so $0\text{ km}$ is at the bottom. Overlays the computed IME trace (solid black line) and reference $M_1$ (dashed red line).
   - **Figure 2 (3D Winds):** Plots 3 subplots for $U(z)$, $V(z)$, $W(z)$ comparing IME vs reference wind profiles.
2. **`ime_report.m` (Single-Beam Verification):**
   - Generates a 3-panel figure:
     - (a) Raw Spectrum (showing DC ground clutter spike).
     - (b) Cleaned Spectrum with overlaid computed and reference traces.
     - (c) Adaptive Windows showing white rectangular bounding boxes $[v_{\text{lower}}, v_{\text{upper}}]$ at every altitude gate.

---

# Module 4: Viva Defense Guide (Examiner Q&A)

Here are the most critical technical questions examiners ask during radar signal processing vivas, along with model answers:

---

### Q1: Why do you need IME when traditional radars already calculate Doppler moments using the pulse-pair or simple peak-picking method?
> **Answer:**  
> Traditional peak-picking simply selects the global maximum bin ($\max_k P(k)$). In high-SNR regions (low altitudes), this works fine. However, in the upper troposphere ($> 5\text{ km}$), atmospheric backscatter drops by $30\text{ to }40\text{ dB}$, falling close to the noise floor. Under low SNR, random noise spikes or interference can easily be taller than the real atmospheric echo. Traditional algorithms lock onto these noise spikes, producing catastrophic jumps in the wind profile.  
> IME solves this by combining **adaptive windowing** (restricting the search near the wind from the previous height) and **dynamic programming cost optimization** (enforcing physical wind shear continuity).

---

### Q2: Why does the raw Doppler spectrum have a tall peak at exactly 0 m/s, and how did you handle it?
> **Answer:**  
> The peak at $0\text{ m/s}$ is **Ground Clutter** caused by stationary objects (trees, terrain, towers) illuminated by antenna sidelobes, as well as hardware ADC DC offsets. Because stationary targets have zero Doppler shift, their returned power concentrates in the DC bin ($\text{dc\_idx} = N_{\text{FFT}}/2 + 1$).  
> We remove it in `ime_preprocess.m` by discarding bins $[\text{dc\_idx}-1, \text{dc\_idx}+1]$ and replacing them with linear interpolation between the clean boundary bins $(\text{dc\_idx}-2)$ and $(\text{dc\_idx}+2)$.

---

### Q3: Explain the statistical principle behind the Hildebrand–Sekhon noise estimation method.
> **Answer:**  
> The Hildebrand–Sekhon method exploits the fact that for white Gaussian noise, the power spectrum follows a known statistical distribution whose ratio of mean squared to variance satisfies $\frac{\mu^2}{\sigma^2} = M$, where $M$ is the number of incoherent integrations.  
> The algorithm sorts all spectral samples in ascending order and iteratively computes running mean $P_n$ and running variance $Q_n$. As long as samples belong to white noise, $R_n = \frac{P_n^2}{M Q_n} > 1$. As soon as signal samples (the wind echo) are included, the variance spikes and $R_n$ drops below 1. The threshold index $k$ where $R_n > 1$ defines the true noise floor $P_{\text{noise}} = P_k$.

---

### Q4: Why did we observe a speckled background in the spectrum after noise subtraction, and why is this physically expected?
> **Answer:**  
> The Hildebrand–Sekhon algorithm estimates the **mean** noise level $\mu$. Real thermal noise has statistical variance $\sigma = \mu / \sqrt{M}$.  
> When we subtract the mean noise level:
> - About $50\%$ of noise samples fall below the mean and become negative; these are clamped to $0$, which in logarithmic scale ($10\log_{10}$) maps to $-120\text{ dB}$ (deep blue/purple).
> - The other $50\%$ of noise samples fluctuate above the mean and remain positive ($+1\sigma$ to $+3\sigma$), mapping to $-30\text{ to } -40\text{ dB}$ (cyan/green).  
> The decibel log-scale magnifies this difference, creating visual speckles. This is physical reality, and it is the exact reason why IME uses adaptive windowing rather than relying purely on noise subtraction.

---

### Q5: In `ime_profile_tracing.m`, why are the weights chosen as $w_1 = 0.4$ and $w_2 = 0.6$ instead of $0.5 / 0.5$?
> **Answer:**  
> $w_1 = 0.4$ is the continuity weight (trapezoidal shear score) and $w_2 = 0.6$ is the SNR confidence weight. We give slightly higher priority to SNR ($0.6 > 0.4$) because a genuinely strong atmospheric echo must be trusted even if it undergoes a natural localized wind shear. If continuity were weighted too heavily ($w_1 > w_2$), the algorithm might follow a smooth path through weak noise rather than jumping to a real, sharp atmospheric shear layer.

---

### Q6: How does the Doppler Beam Swinging (DBS) method cancel out vertical wind contamination from horizontal wind measurements?
> **Answer:**  
> An oblique radar beam tilted by off-zenith angle $\theta$ measures a radial velocity:
> $$v_r = (U\sin\phi + V\cos\phi)\sin\theta + W\cos\theta$$
> For opposite beams (e.g., East at $\phi = 90^\circ$ and West at $\phi = 270^\circ$):
> $$v_{r,E} = +U\sin\theta + W\cos\theta, \quad v_{r,W} = -U\sin\theta + W\cos\theta$$
> When we subtract the two beams:
> $$v_{r,E} - v_{r,W} = 2U\sin\theta$$
> The vertical wind term $W\cos\theta$ is identical in both beams and cancels out completely, leaving pure horizontal zonal wind $U$.

---

### Q7: Why does the Y-axis need `set(gca, 'YDir', 'normal')` when plotting radar spectra in MATLAB?
> **Answer:**  
> By default, MATLAB's `imagesc` command assumes matrix/image coordinates where row index 1 represents the top of the image and row $N$ represents the bottom (`YDir = 'reverse'`). In atmospheric radar, row index 1 corresponds to range bin 1 (ground level, $0\text{ km}$) and row 173 corresponds to high altitude ($8\text{ km}$). Calling `set(gca, 'YDir', 'normal')` inverts the axis so altitude increases naturally from bottom to top.

---

### Q8: What is the purpose of the 0 dB SNR cutoff in `ime_adaptive_windows.m`?
> **Answer:**  
> When the radar beam propagates above the troposphere into the lower stratosphere, clear-air turbulence drops significantly, and return signal power can fall completely below the receiver noise floor. If an algorithm blindly traces peaks all the way to $20\text{ km}$, it tracks meaningless static noise.  
> The $0\text{ dB}$ SNR cutoff acts as an automated termination criteria: when total peak power is less than or equal to total noise power ($\text{SNR} \le 0\text{ dB}$), the candidate is discarded. This ensures that the algorithm cleanly halts rather than producing false wind data.

---

### Summary Checklist for Presentation Day:
1. **Know your radar specs:** $205\text{ MHz}$ frequency, $\lambda = 1.4624\text{ m}$, $10^\circ$ off-zenith tilt, 5 beams (V, N, E, S, W).
2. **Know the 3 IME stages:**
   - Step A: Preprocessing (`ime_preprocess.m`)
   - Step B: Adaptive Doppler Window (`ime_adaptive_windows.m`)
   - Step C: Dynamic Programming Profile Tracing (`ime_profile_tracing.m`)
3. **Know your validation:** Proved on real dataset `EXP_DBS_CH4_29Jul2026_16_16_17` and synthetic profiles, showing exact match with legacy reference data and superior noise rejection at high altitudes.
