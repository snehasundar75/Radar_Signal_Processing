import numpy as np
import matplotlib.pyplot as plt

# Set IEEE/Textbook style parameters for publication quality
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Helvetica']
plt.rcParams['axes.edgecolor'] = '#333333'
plt.rcParams['axes.linewidth'] = 1.2

# Define Doppler radial velocity range (Nyquist interval: -v_a to +v_a)
v_a = 15.0  # Nyquist velocity (m/s)
v = np.linspace(-v_a, v_a, 1000)

# Doppler Radar Parameters (Doviak & Zrnić Gaussian Model)
v_mean = 3.5    # 1st Moment: Mean Doppler Velocity (m/s)
sigma_v = 2.0   # 2nd Moment: Doppler Spectrum Width (m/s)
P_s = 25.0      # 0th Moment: Total Signal Power / Area
N_0 = 0.5       # White Gaussian Noise Floor Level (PSD)

# Gaussian Doppler Spectrum Equation (Doviak & Zrnić)
S_v = (P_s / (np.sqrt(2 * np.pi) * sigma_v)) * np.exp(-((v - v_mean)**2) / (2 * sigma_v**2)) + N_0

# Create figure
fig, ax = plt.subplots(figsize=(9, 6), dpi=300)
fig.patch.set_facecolor('white')
ax.set_facecolor('#FAFAFA')

# Plot background noise floor and Gaussian signal
ax.axhline(N_0, color='#666666', linestyle='--', linewidth=1.5, label='Mean Noise Level ($N_0$)')
ax.plot(v, S_v, color='#1F77B4', linewidth=2.5, label='Doppler Power Spectrum $S(v)$')

# Fill the signal area above noise floor (0th Moment: Total Power / Reflectivity)
ax.fill_between(v, S_v, N_0, where=(S_v >= N_0), color='#1F77B4', alpha=0.2, label='0th Moment: Signal Power ($P_s$)')

# Annotate 1st Moment: Mean Doppler Velocity (v_mean)
peak_val = np.max(S_v)
ax.plot([v_mean, v_mean], [0, peak_val], color='#D62728', linestyle='-.', linewidth=1.8)
ax.scatter([v_mean], [peak_val], color='#D62728', s=40, zorder=5)
ax.text(v_mean + 0.3, peak_val * 0.92, '1st Moment:\nMean Velocity ($\overline{v}$)', color='#D62728', fontsize=11, fontweight='bold')

# Annotate 2nd Moment: Spectrum Width (sigma_v) at 1/sqrt(e) or 0.606 of peak above noise
width_level = N_0 + (peak_val - N_0) * np.exp(-0.5)
ax.annotate('', xy=(v_mean - sigma_v, width_level), xytext=(v_mean + sigma_v, width_level),
            arrowprops=dict(arrowstyle='<->', color='#2CA02C', lw=2.0))
ax.text(v_mean + 0.5, width_level + 0.2, '2nd Moment:\nSpectrum Width ($2\sigma_v$)', color='#2CA02C', fontsize=11, fontweight='bold')

# Annotate Noise Floor N0
ax.text(-v_a + 0.8, N_0 + 0.15, 'Noise Floor Level ($N_0$)', color='#444444', fontsize=11, fontstyle='italic')

# Annotate Nyquist Velocity limits
ax.axvline(-v_a, color='#333333', linestyle=':', linewidth=1.2)
ax.axvline(v_a, color='#333333', linestyle=':', linewidth=1.2)

# Formatting Labels & Title
ax.set_title("Idealized Weather Radar Doppler Spectrum & Spectral Moments\n(Inspired by Doviak & Zrnić, *Doppler Radar and Weather Observations*)", 
             fontsize=13, fontweight='bold', pad=15)
ax.set_xlabel("Radial Doppler Velocity, $v$ (m/s)  [Nyquist Interval: $-v_a$ to $+v_a$]", fontsize=12, fontweight='bold', labelpad=8)
ax.set_ylabel("Power Spectral Density, $S(v)$ (Linear Scale)", fontsize=12, fontweight='bold', labelpad=8)

ax.set_xlim(-v_a, v_a)
ax.set_ylim(0, peak_val * 1.15)
ax.grid(True, which='both', linestyle=':', linewidth=0.8, alpha=0.6)
ax.legend(loc='upper left', frameon=True, facecolor='white', edgecolor='#CCCCCC', fontsize=10.5)

# Save figures in publication-ready formats
plt.tight_layout()
import os
os.makedirs('c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots', exist_ok=True)
plt.savefig('c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots/doviak_zrnic_doppler_spectrum.png', dpi=300)
plt.savefig('c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots/doviak_zrnic_doppler_spectrum.pdf')
print("Figure successfully saved to plots/doviak_zrnic_doppler_spectrum.png and .pdf")
