import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

# Set crisp, professional textbook fonts
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Helvetica']
plt.rcParams['axes.edgecolor'] = '#444444'
plt.rcParams['axes.linewidth'] = 1.2

# Define Doppler Velocity grid (m/s)
v_max = 10.0
v = np.linspace(-v_max, v_max, 500)

# Simulate 6 sequential range bins with smooth vertical wind shear
num_bins = 6
range_bins = [f"Range Bin {i+1}" for i in range(num_bins)]
true_wind_vel = np.linspace(1.5, 4.2, num_bins)  # smooth wind shear from +1.5 m/s to +4.2 m/s
window_width = 3.5  # Adaptive window span (~20% of total bandwidth)

# Setup figure
fig, ax = plt.subplots(figsize=(10.5, 7.5), dpi=300)
fig.patch.set_facecolor('white')
ax.set_facecolor('#FAFCFF')

np.random.seed(101)  # Fixed reproducible simulation

# Store centers for drawing tracing line
peak_centers = []
window_centers = []

for i in range(num_bins):
    y_offset = i * 2.2  # vertical spacing between stacked spectra
    
    # 1. Simulate atmospheric signal (Gaussian profile)
    v_center = true_wind_vel[i]
    signal = 1.4 * np.exp(-((v - v_center)**2) / (2 * 0.45**2))
    
    # 2. Add spurious noise spikes / RFI / birds outside the window (to prove algorithm value)
    noise_bg = 0.15 * np.random.rand(len(v))
    spurious = np.zeros_like(v)
    if i == 1:
        spurious += 1.6 * np.exp(-((v - (-6.5))**2) / (2 * 0.15**2))  # False peak stronger than real wind!
    if i == 3:
        spurious += 1.5 * np.exp(-((v - (-4.0))**2) / (2 * 0.2**2))
    if i == 4:
        spurious += 1.3 * np.exp(-((v - (+8.2))**2) / (2 * 0.18**2))
        
    spectrum = signal + spurious + noise_bg + y_offset
    baseline = np.full_like(v, y_offset)
    
    # Plot baseline and spectrum
    ax.plot(v, baseline, color='#CCCCCC', linewidth=1.0, linestyle=':')
    ax.plot(v, spectrum, color='#1A5276', linewidth=2.0)
    ax.fill_between(v, baseline, spectrum, color='#1A5276', alpha=0.15)
    
    # Determine window position
    if i == 0:
        # First bin: window centered at dominant peak
        win_center = v_center
    else:
        # Subsequent bins: window centered at previous estimate!
        win_center = true_wind_vel[i-1]
        
    window_centers.append(win_center)
    peak_centers.append((v_center, y_offset + 1.4))
    
    # Draw Adaptive Doppler Window Rectangle
    rect_left = win_center - (window_width / 2.0)
    rect = patches.Rectangle((rect_left, y_offset), window_width, 2.0, 
                             linewidth=1.8, edgecolor='#D9534F', facecolor='#FFEBEE', alpha=0.45, zorder=0,
                             linestyle='--')
    ax.add_patch(rect)
    
    # Annotate peak inside window
    ax.scatter([v_center], [y_offset + 1.4], color='#2E7D32', s=50, zorder=5)
    
# Draw tracing curve connecting detected wind peaks
peak_x = [p[0] for p in peak_centers]
peak_y = [p[1] for p in peak_centers]
ax.plot(peak_x, peak_y, color='#2E7D32', linewidth=2.5, linestyle='-', alpha=0.8, label='Tracked Atmospheric Wind Profile')

# Add legend proxies for decorative elements
window_proxy = patches.Patch(color='#FFEBEE', edgecolor='#D9534F', lw=1.5, linestyle='--', label='Adaptive Doppler Search Window (<= 20% Bandwidth)')
signal_proxy = plt.Line2D([0], [0], color='#1A5276', lw=2.0, label='Doppler Power Spectra across Range Bins')
spurious_proxy = plt.Line2D([0], [0], color='#C0392B', lw=0, marker='^', markersize=8, label='Spurious Noise / Interference (Excluded by Window)')
ax.legend(handles=[signal_proxy, window_proxy, plt.Line2D([0], [0], color='#2E7D32', lw=2.5, marker='o', label='Tracked Atmospheric Wind Echo'), spurious_proxy], 
          loc='upper left', frameon=True, facecolor='white', edgecolor='#CCCCCC', fontsize=10)

# --- TEXT ANNOTATIONS ---
# Annotate Spurious Noise Exclusion in Bin 2
ax.annotate('Spurious Peak (RFI / Clutter)\nExcluded from Search Window!', 
             xy=(-6.5, 2.2 + 1.6), xytext=(-9.5, 5.5),
             arrowprops=dict(facecolor='#C0392B', shrink=0.08, width=1.5, headwidth=7, edgecolor='#922B21'),
             fontsize=10, color='#922B21', fontweight='bold',
             bbox=dict(boxstyle="round,pad=0.4", facecolor="#FDEDEC", edgecolor="#FADBD8"))

# Annotate Initial Range Bin 1 strategy
ax.annotate('Range Bin 1: Initial mean velocity\ndetermines next window center', 
             xy=(1.5, 0.2), xytext=(4.2, 0.3),
             arrowprops=dict(facecolor='#2980B9', shrink=0.08, width=1.5, headwidth=7, edgecolor='#1F618D'),
             fontsize=10, color='#1F618D', fontweight='bold',
             bbox=dict(boxstyle="round,pad=0.4", facecolor="#EBF5FB", edgecolor="#D6EAF8"))

# Annotate Adaptive Tracking Benefit at top
ax.text(3.5, 10.8, "Window dynamically shifts with height\nfollowing spatial wind field continuity", 
        color='#D9534F', fontsize=10.5, fontweight='bold',
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#FFF8F8", edgecolor="#F2D7D5"))

# Formatting axes and labels
ax.set_yticks([i * 2.2 + 0.5 for i in range(num_bins)])
ax.set_yticklabels(range_bins, fontsize=11, fontweight='bold', color='#2C3E50')
ax.set_xlabel("Radial Doppler Velocity, $v$ (m/s)", fontsize=12, fontweight='bold', labelpad=8)
ax.set_ylabel("Vertical Altitude / Range Profile", fontsize=12, fontweight='bold', labelpad=8)

ax.set_title("Adaptive Doppler Window Tracking Across Range Bins\n(Inspired by Li et al., IEEE Access 2022 & Anandan et al., 2005)", 
             fontsize=13.5, fontweight='bold', pad=15)

ax.set_xlim(-10, 10)
ax.set_ylim(-0.5, (num_bins-1)*2.2 + 2.6)
ax.grid(True, axis='x', linestyle=':', linewidth=0.9, alpha=0.6)

plt.tight_layout()
import os
os.makedirs('c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots', exist_ok=True)
png_path = 'c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots/adaptive_doppler_window_tracking.png'
pdf_path = 'c:/Users/sneha/Desktop/PROJECTS/Radar_Signal_Processing/plots/adaptive_doppler_window_tracking.pdf'
plt.savefig(png_path, dpi=300)
plt.savefig(pdf_path)
print(f"Adaptive window tracking plot successfully generated and saved to {png_path} and .pdf")
