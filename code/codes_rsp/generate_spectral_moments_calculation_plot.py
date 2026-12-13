import numpy as np
import matplotlib.pyplot as plt

# Set publication-quality text and formatting standards
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Helvetica', 'Times New Roman']
plt.rcParams['axes.edgecolor'] = '#333333'
plt.rcParams['axes.linewidth'] = 1.2

# 1. Define Doppler velocity grid and discrete FFT bins
v_max = 12.0
v_continuous = np.linspace(-v_max, v_max, 500)
v_bins = np.linspace(-v_max, v_max, 45)  # Discrete FFT velocity bins

# Doppler Signal Parameters
v_mean = 2.5       # 1st Moment: Mean Doppler Velocity (m/s)
sigma_v = 1.8      # 2nd Moment: Spectrum Width (m/s)
P_peak = 22.0      # Peak signal amplitude
N_0 = 2.5          # Receiver Noise Floor

# Gaussian Doppler Power Spectrum equation S(v)
S_v = P_peak * np.exp(-((v_continuous - v_mean)**2) / (2 * sigma_v**2)) + N_0
P_bins = P_peak * np.exp(-((v_bins - v_mean)**2) / (2 * sigma_v**2)) + N_0 + np.random.normal(0, 0.15, size=len(v_bins))
P_bins = np.maximum(P_bins, N_0 * 0.9)  # keep positive

# 2. Setup Figure
fig, ax = plt.subplots(figsize=(12, 7.5), dpi=300)
fig.patch.set_facecolor('white')
ax.set_facecolor('#FDFDFD')

# Plot Noise Floor baseline
ax.axhline(N_0, color='#E41A1C', linestyle='--', linewidth=1.8, label='Receiver Noise Floor ($N_0$)')

# Plot discrete FFT bins (stems) to show sample summation
ax.stem(v_bins, P_bins, linefmt='#888888', markerfmt='o', basefmt=' ', label='Discrete FFT Bins $P(k)$')
for line in ax.lines[-3:]:  # adjust marker aesthetics
    if hasattr(line, 'set_markersize'):
        line.set_markersize(4.0)
        line.set_color('#666666')

# Fill Area Under the Curve Above Noise Floor (0th Moment / Reflectivity)
signal_mask = S_v >= N_0
ax.fill_between(v_continuous, S_v, N_0, where=signal_mask, color='#377EB8', alpha=0.35, 
                label='Area Above Noise: Total Signal Power / Reflectivity ($P_s \sim Z$)')

# Plot smooth continuous envelope S(v)
ax.plot(v_continuous, S_v, color='#1F78B4', linewidth=2.8, label='Doppler Spectrum Envelope $S(v)$')

# 3. Highlight 1st Moment: Mean Doppler Velocity (Centroid/Peak Line)
ax.plot([v_mean, v_mean], [0, P_peak + N_0], color='#E7298A', linestyle='-.', linewidth=2.2, label='1st Moment: Mean Velocity ($\overline{v}$)')
ax.scatter([v_mean], [P_peak + N_0], color='#E7298A', s=70, zorder=6, edgecolor='black', linewidth=1.2)

# 4. Highlight 2nd Moment: Spectrum Width (Standard Deviation / Dispersion Span)
width_y = N_0 + P_peak * np.exp(-0.5)  # 1/sqrt(e) height or standard deviation level
ax.plot([v_mean - sigma_v, v_mean + sigma_v], [width_y, width_y], color='#4DAF4A', linewidth=3.0, zorder=5)
ax.scatter([v_mean - sigma_v, v_mean + sigma_v], [width_y, width_y], color='#4DAF4A', s=50, marker='|', linewidth=3, zorder=6)
# Add double ended arrow for visual flair
ax.annotate('', xy=(v_mean - sigma_v, width_y), xytext=(v_mean + sigma_v, width_y),
            arrowprops=dict(arrowstyle='<->', color='#255E24', lw=2.0))

# --- ANNOTATION BOXES WITH STATISTICAL FORMULAS ---

# Box 1: 0th Moment (Area / Reflectivity) - Top Left
box0_text = ("[0th Moment] Signal Power & Reflectivity ($P_s$, $Z$)\n" +
             "• Total echoed electromagnetic power from scatterers.\n" +
             "• Computed as AREA UNDER GRAPH above noise floor $N_0$:\n" +
             "  $P_s = \int [S(v) - N_0] dv \simeq \sum [P(k) - N_0]$")
ax.annotate(box0_text, xy=(v_mean - 1.2, N_0 + P_peak * 0.35), xytext=(-11.5, 17.0),
            arrowprops=dict(facecolor='#377EB8', shrink=0.05, width=1.8, headwidth=8, edgecolor='#1F78B4'),
            fontsize=10, color='#0D4A70', fontweight='medium',
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#EBF4FB", edgecolor="#377EB8", lw=1.5, alpha=0.95))

# Box 2: 1st Moment (Mean Doppler Velocity) - Top Center / Above Peak
box1_text = ("[1st Moment] Mean Doppler Velocity ($\overline{v}$)\n" +
             "• Power-weighted centroid (dominant wind / target velocity).\n" +
             "  $\overline{v} = (1/P_s) \int v [S(v) - N_0] dv \simeq (1/P_s) \sum v_k [P(k) - N_0]$")
ax.annotate(box1_text, xy=(v_mean, P_peak + N_0 - 0.2), xytext=(-3.5, 27.0),
            arrowprops=dict(facecolor='#E7298A', shrink=0.08, width=1.8, headwidth=8, edgecolor='#A81B60'),
            fontsize=10, color='#7A0E46', fontweight='medium',
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#FCEEF6", edgecolor="#E7298A", lw=1.5, alpha=0.95))

# Box 3: 2nd Moment (Spectrum Width / Variance) - Right Side
box2_text = ("[2nd Moment] Doppler Spectrum Width ($\sigma_v$)\n" +
             "• Velocity dispersion (turbulence, wind shear, beam spreading).\n" +
             "  $\sigma_v^2 = (1/P_s) \int (v - \overline{v})^2 [S(v) - N_0] dv$")
ax.annotate(box2_text, xy=(v_mean + sigma_v, width_y), xytext=(3.2, 12.0),
            arrowprops=dict(facecolor='#4DAF4A', shrink=0.05, width=1.8, headwidth=8, edgecolor='#255E24'),
            fontsize=10, color='#1A4E19', fontweight='medium',
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#EAF5E9", edgecolor="#4DAF4A", lw=1.5, alpha=0.95))

# Annotate Noise Floor at Bottom Left
ax.text(-11.6, N_0 - 1.6, "Receiver Noise Floor ($N_0$): Subtracted from each frequency bin before summing moments!", 
        color='#B2182B', fontsize=10, fontweight='bold', fontstyle='italic',
        bbox=dict(boxstyle="square,pad=0.3", facecolor="#FFF5F5", edgecolor="#E41A1C", lw=1.0))

# Formatting & Axes Labels
ax.set_title("Calculation of Radar Doppler Spectral Moments: Reflectivity, Mean Velocity, & Spectrum Width\n(How Area Under Graph and Discrete FFT Frequency Bins Relate to Physical Parameters)", 
             fontsize=13, fontweight='bold', pad=16)
ax.set_xlabel("Radial Doppler Velocity, $v$ (m/s)   [Derived from FFT Frequency Bins $k$]", fontsize=11.5, fontweight='bold', labelpad=10)
ax.set_ylabel("Power Spectral Density, $P(k)$ or $S(v)$ (Linear Scale)", fontsize=11.5, fontweight='bold', labelpad=10)

ax.set_xlim(-v_max, v_max)
ax.set_ylim(0, 33)
ax.grid(True, which='both', linestyle=':', linewidth=0.9, alpha=0.6)
ax.legend(loc='lower right', frameon=True, facecolor='white', edgecolor='#CCCCCC', fontsize=9.5)

# Add secondary top axis showing discrete DFT frequency bin k equivalents
ax_top = ax.twiny()
ax_top.set_xlim(ax.get_xlim())
bin_ticks = np.linspace(-10, 10, 11)
ax_top.set_xticks(bin_ticks)
ax_top.set_xticklabels([f"k={int(round(b * 3))}" if b != 0 else "k=0" for b in bin_ticks], fontsize=9, color='#555555')
ax_top.set_xlabel("Corresponding Discrete Fourier Transform (DFT) Bin Index, $k$", fontsize=11, color='#555555', labelpad=8, fontweight='bold')

plt.tight_layout()

import os
os.makedirs('c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots', exist_ok=True)
plot_png = 'c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots/doppler_moments_calculation_explanation.png'
plot_pdf = 'c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots/doppler_moments_calculation_explanation.pdf'
plt.savefig(plot_png, dpi=300)
plt.savefig(plot_pdf)
print(f"Plot successfully saved to: {plot_png} and .pdf")
