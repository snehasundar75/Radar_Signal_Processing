import numpy as np
import matplotlib.pyplot as plt

# Set clean, minimalist font and style parameters
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Helvetica']
plt.rcParams['axes.edgecolor'] = '#444444'
plt.rcParams['axes.linewidth'] = 1.2

# Define smooth velocity grid
v = np.linspace(-10, 10, 500)

# Doppler parameters
v_mean = 1.5      # 1st Moment: Mean Velocity
sigma_v = 1.8     # 2nd Moment: Spectrum Width
P_peak = 20.0     # Peak Signal Power
N_0 = 2.0         # Noise Floor

# Gaussian Doppler Spectrum Curve
S_v = P_peak * np.exp(-((v - v_mean)**2) / (2 * sigma_v**2)) + N_0

# Create simple, clean figure
fig, ax = plt.subplots(figsize=(9, 6), dpi=300)
fig.patch.set_facecolor('white')
ax.set_facecolor('#FFFFFF')

# 1. Noise Floor (Baseline)
ax.axhline(N_0, color='#777777', linestyle='--', linewidth=1.8, label='Noise Floor ($N_0$)')

# 2. 0th Moment: Area under curve above noise (Reflectivity / Total Signal Power)
ax.fill_between(v, S_v, N_0, where=(S_v >= N_0), color='#4A90E2', alpha=0.35, 
                label='0th Moment: Area Under Curve = Signal Power & Reflectivity ($P_s \sim Z$)')

# 3. Plot main spectral profile
ax.plot(v, S_v, color='#1A5276', linewidth=3.0, label='Doppler Power Spectrum $S(v)$')

# 4. 1st Moment: Mean Doppler Velocity (Center Peak Line)
ax.plot([v_mean, v_mean], [0, P_peak + N_0], color='#D9534F', linestyle='-.', linewidth=2.5, label='1st Moment: Mean Doppler Velocity ($\overline{v}$)')
ax.scatter([v_mean], [P_peak + N_0], color='#D9534F', s=60, zorder=6, edgecolor='white', linewidth=1.2)
ax.text(v_mean + 0.3, P_peak + N_0 - 2.5, '1st Moment:\nMean Velocity ($\overline{v}$)', color='#D9534F', fontsize=12, fontweight='bold')

# 5. 2nd Moment: Spectrum Width (Dispersion)
width_level = N_0 + P_peak * np.exp(-0.5)  # 1/sqrt(e) height
ax.annotate('', xy=(v_mean - sigma_v, width_level), xytext=(v_mean + sigma_v, width_level),
            arrowprops=dict(arrowstyle='<->', color='#27AE60', lw=2.5))
ax.text(v_mean - 1.2, width_level + 0.6, '2nd Moment: Spectrum Width ($2\sigma_v$)', color='#27AE60', fontsize=11.5, fontweight='bold')

# Direct, intuitive text inside the shaded area for 0th Moment
ax.text(v_mean - 4.5, N_0 + 4.0, 
        "0th Moment:\nShaded Area = Total Signal Power\nDirectly proportional to Reflectivity ($Z$)", 
        fontsize=11, color='#1A5276', fontweight='bold',
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#F4FAFF", edgecolor="#4A90E2", lw=1.5, alpha=0.9))

# Simple noise floor label
ax.text(-9.5, N_0 + 0.4, 'Receiver Noise Floor Level ($N_0$)', color='#666666', fontsize=11, fontstyle='italic')

# Clean formatting & labels
ax.set_title("Physical Interpretation of Doppler Spectral Moments", fontsize=15, fontweight='bold', pad=15)
ax.set_xlabel("Radial Doppler Velocity, $v$ (m/s)", fontsize=13, fontweight='bold', labelpad=8)
ax.set_ylabel("Power Spectral Density, $S(v)$", fontsize=13, fontweight='bold', labelpad=8)

ax.set_xlim(-10, 10)
ax.set_ylim(0, 26)
ax.grid(True, linestyle=':', linewidth=0.8, alpha=0.5)
ax.legend(loc='upper left', frameon=True, facecolor='white', edgecolor='#E0E0E0', fontsize=10.5)

plt.tight_layout()

import os
os.makedirs('c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots', exist_ok=True)
plot_png = 'c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots/doppler_moments_simple.png'
plot_pdf = 'c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots/doppler_moments_simple.pdf'
plt.savefig(plot_png, dpi=300)
plt.savefig(plot_pdf)
print(f"Simple plot saved successfully to {plot_png} and .pdf")
