import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

# Set publication-quality text and formatting standards
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Helvetica', 'Times New Roman']
plt.rcParams['axes.edgecolor'] = '#333333'
plt.rcParams['axes.linewidth'] = 1.2

# --- SIMULATION PARAMETERS ---
N = 128  # Number of pulses / samples
T_s = 1e-3  # Pulse repetition time (PRT) in seconds (1 ms -> PRF = 1000 Hz)
t = np.arange(N) * T_s
n_idx = np.arange(N)

# Radar Parameters
lam = 0.1  # Radar wavelength in meters (S-band / 10 cm)
v_a = (lam / (4 * T_s))  # Nyquist velocity: +/- 25 m/s

# 1. Simulate Time-Domain Complex Signal x(n) = I(n) + j*Q(n)
np.random.seed(42)  # For reproducible academic plot

# (A) Ground Clutter: high amplitude, zero Doppler velocity (DC), very slow phase fluctuation
clutter = 15.0 * np.exp(1j * 2 * np.pi * 0.05 * t) * np.ones_like(t)

# (B) Weather / Atmospheric Signal: centered at Doppler velocity v_weather = -9 m/s
# f_doppler = -2 * v / lambda
v_weather = -9.0
f_weather = -2 * v_weather / lam  # +180 Hz
sigma_v_weather = 2.2  # Spectrum width (m/s) -> introduces phase/amplitude decorrelation
# Generate Gaussian spectrum shape in frequency domain for weather signal
freqs = np.fft.fftshift(np.fft.fftfreq(N, T_s))
vels = -freqs * lam / 2.0  # Radial velocity axis

weather_psd_shape = np.exp(-((vels - v_weather)**2) / (2 * sigma_v_weather**2))
weather_spectrum_complex = np.sqrt(weather_psd_shape) * np.exp(1j * np.random.uniform(0, 2*np.pi, N))
weather_time = np.fft.ifft(np.fft.ifftshift(weather_spectrum_complex))
weather_time = weather_time / np.max(np.abs(weather_time)) * 4.5  # Scale weather amplitude

# (C) Receiver Noise: white Gaussian noise
noise = 0.4 * (np.random.randn(N) + 1j * np.random.randn(N))

# Total received time-domain samples x(n)
x_n = clutter + weather_time + noise

# Extract I and Q samples
I_n = np.real(x_n)
Q_n = np.imag(x_n)

# 2. Compute Doppler Power Spectrum P(k) = |X(k)|^2 via FFT
X_k = np.fft.fftshift(np.fft.fft(x_n * np.blackman(N)))  # Windowed FFT to reduce side-lobes in display
P_k = np.abs(X_k)**2

# Convert power to decibels (dB) for standard radar spectral display
P_k_dB = 10 * np.log10(P_k / np.max(P_k)) + 45.0  # Normalized peak to 45 dB

# Create a smooth analytical profile overlay to clearly illustrate textbook components for the figure
smooth_vels = np.linspace(-v_a, v_a, 1000)
clutter_profile = 45.0 * np.exp(-(smooth_vels**2) / (2 * 0.4**2))
weather_profile = 28.0 * np.exp(-((smooth_vels - v_weather)**2) / (2 * sigma_v_weather**2))
noise_floor_val = 5.0
composite_profile = np.maximum(clutter_profile, np.maximum(weather_profile, noise_floor_val))

# --- CREATE TWO-PANEL FIGURE ---
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), dpi=300, gridspec_kw={'height_ratios': [1, 1.25]})
fig.patch.set_facecolor('white')

# --- PANEL (A): TIME DOMAIN SAMPLES ---
ax1.set_facecolor('#FAFAFA')
ax1.plot(n_idx, I_n, color='#1F77B4', linewidth=1.8, label=r'In-Phase ($I$) Sample, $\Re\{x(n)\}$')
ax1.plot(n_idx, Q_n, color='#FF7F0E', linestyle='--', linewidth=1.8, label=r'Quadrature ($Q$) Sample, $\Im\{x(n)\}$')
ax1.set_title(r"(a) Time-Domain Radar Echo: Complex In-Phase ($I$) & Quadrature ($Q$) Samples $x(n)$", 
              fontsize=13, fontweight='bold', pad=10)
ax1.set_xlabel(r"Sample / Pulse Index, $n \in [0, N-1]$", fontsize=11, fontweight='bold', labelpad=6)
ax1.set_ylabel(r"Amplitude", fontsize=11, fontweight='bold', labelpad=6)
ax1.set_xlim(0, N-1)
ax1.grid(True, linestyle=':', alpha=0.7)
ax1.legend(loc='upper right', frameon=True, facecolor='white', edgecolor='#CCCCCC', fontsize=10.5)

# Annotation on Panel (a) explaining need for FFT
ax1.text(3, np.min(I_n)*0.85, 
         r"$\rightarrow$ Velocity distribution of scatterers is not directly visible in time domain; requires FFT.", 
         fontsize=10, fontstyle='italic', bbox=dict(boxstyle="round,pad=0.4", facecolor="#F0F8FF", edgecolor="#A9A9A9", alpha=0.9))

# --- PANEL (B): FREQUENCY DOMAIN DOPPLER SPECTRUM ---
ax2.set_facecolor('#FAFAFA')

# Plot simulated spectral bins P(k)
ax2.plot(vels, P_k_dB, color='#A0A0A0', linewidth=1.2, linestyle=':', alpha=0.8, label=r'FFT Frequency Bins $P(k) = |X(k)|^2$')
# Plot smooth envelope highlighting physical interpretation
ax2.plot(smooth_vels, composite_profile, color='#2CA02C', linewidth=2.5, label='Doppler Spectral Envelope')

# Highlight Noise Floor
ax2.axhline(noise_floor_val, color='#D62728', linestyle='--', linewidth=1.5, label=r'Receiver Noise Floor ($N_0$)')

# Annotations for Section 2.2 concepts
# 1. Ground Clutter at 0 m/s (DC)
ax2.annotate('Ground Clutter\n(Stationary Targets at 0 m/s / DC)', 
             xy=(0, 44), xytext=(4, 40),
             arrowprops=dict(facecolor='#333333', shrink=0.05, width=1.5, headwidth=7),
             fontsize=10.5, fontweight='bold', color='#333333', bbox=dict(boxstyle='round,pad=0.3', facecolor='#FFFFE0', edgecolor='#CCCC00'))

# 2. Weather Echo (Spectral Peak & Width)
ax2.annotate(r'Weather Echo / Atmospheric Target' + '\n' + r'• Peak Location $\rightarrow$ Dominant Radial Velocity ($\overline{v}$)' + '\n' + r'• Spectral Spread $\rightarrow$ Velocity Variance / Width ($\sigma_v$)', 
             xy=(v_weather, 28), xytext=(-24, 34),
             arrowprops=dict(facecolor='#1F77B4', shrink=0.05, width=1.5, headwidth=7),
             fontsize=10, fontweight='bold', color='#004C99', bbox=dict(boxstyle='round,pad=0.4', facecolor='#E6F2FF', edgecolor='#66B2FF'))

# 3. Noise Floor text
ax2.text(12, noise_floor_val + 2, r'Receiver Noise Floor & Spurious Contributions', color='#D62728', fontsize=10, fontweight='bold')

ax2.set_title(r"(b) Frequency-Domain Doppler Power Spectrum $P(k) = |X(k)|^2$ via Fast Fourier Transform (FFT)", 
              fontsize=13, fontweight='bold', pad=10)
ax2.set_xlabel(r"Radial Doppler Velocity, $v$ (m/s)   [Proportional to Doppler Frequency Bin $k$]", fontsize=11, fontweight='bold', labelpad=6)
ax2.set_ylabel(r"Doppler Power Spectrum, $P(k)$ (dB)", fontsize=11, fontweight='bold', labelpad=6)

ax2.set_xlim(-v_a, v_a)
ax2.set_ylim(0, 52)
ax2.grid(True, which='both', linestyle=':', alpha=0.7)
ax2.legend(loc='upper left', frameon=True, facecolor='white', edgecolor='#CCCCCC', fontsize=10)

# Add top axis showing DFT Bin indices k from -N/2 to N/2
ax2_top = ax2.twiny()
ax2_top.set_xlim(ax2.get_xlim())
bin_ticks = np.linspace(-v_a, v_a, 9)
bin_labels = [f"k={int(round(-b * (N / (2 * v_a))))}" if b != 0 else "k=0\n(DC)" for b in bin_ticks]
ax2_top.set_xticks(bin_ticks)
ax2_top.set_xticklabels(bin_labels, fontsize=9, color='#555555')
ax2_top.set_xlabel(r"Discrete Fourier Transform (DFT) Bin Index, $k$", fontsize=10.5, color='#555555', labelpad=8, fontweight='bold')

plt.tight_layout()
import os
os.makedirs('c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots', exist_ok=True)
plt.savefig('c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots/doppler_spectrum_processing.png', dpi=300)
plt.savefig('c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots/doppler_spectrum_processing.pdf')
print("Figure successfully generated and saved to plots/doppler_spectrum_processing.png and .pdf")
