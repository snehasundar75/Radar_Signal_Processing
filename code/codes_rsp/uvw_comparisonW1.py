import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os

base_path = r"C:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing"
image_path= r"C:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing\plots"

f_b1 = "EXP_DBS_CH4_03Jun2021_12_56_06_Beam1_W1_Az_0.00_Oz_0.00.csv"
f_b2 = "EXP_DBS_CH4_03Jun2021_12_56_06_Beam2_W1_Az_90.00_Oz_10.00.csv"
f_b3 = "EXP_DBS_CH4_03Jun2021_12_56_06_Beam3_W1_Az_270.00_Oz_10.00.csv"
f_b4 = "EXP_DBS_CH4_03Jun2021_12_56_06_Beam4_W1_Az_180.00_Oz_10.00.csv"
f_b5 = "EXP_DBS_CH4_03Jun2021_12_56_06_Beam5_W1_Az_0.00_Oz_10.00.csv"
f_ref = "EXP_DBS_CH4_03Jun2021_12_56_06_W1.csv"

freq_mhz = 205
c = 300000000
wavelength = c / (freq_mhz * 1e6)
# Vr = -(lambda / 2) * fd
scale_factor = -wavelength / 2
theta = np.deg2rad(10) # 10 degree zenith angle

def load_and_convert(filename):
    df = pd.read_csv(os.path.join(base_path, filename))
    # Rename Doppler column-'M1' 
    df = df.rename(columns={'M1 Mean Doppler (Hz)': 'M1'})
    df['Vr'] = df['M1'] * scale_factor
    return df[['Height (km)', 'Vr']]

df1 = load_and_convert(f_b1).rename(columns={'Vr': 'Vr1'})
df2 = load_and_convert(f_b2).rename(columns={'Vr': 'Vr2'})
df3 = load_and_convert(f_b3).rename(columns={'Vr': 'Vr3'})
df4 = load_and_convert(f_b4).rename(columns={'Vr': 'Vr4'})
df5 = load_and_convert(f_b5).rename(columns={'Vr': 'Vr5'})

df = df1.merge(df2, on='Height (km)').merge(df3, on='Height (km)')
df = df.merge(df4, on='Height (km)').merge(df5, on='Height (km)')

df['u_calc'] = (df['Vr2'] - df['Vr3']) / (2 * np.sin(theta))
df['v_calc'] = (df['Vr5'] - df['Vr4']) / (2 * np.sin(theta))
df['w_calc'] = df['Vr1']

ref_df = pd.read_csv(os.path.join(base_path, f_ref))

from scipy.interpolate import interp1d
f_u = interp1d(df['Height (km)']*np.cos(np.radians(10))-0.16577, df['u_calc'], fill_value="extrapolate")
f_v = interp1d(df['Height (km)']*np.cos(np.radians(10))-0.16577, df['v_calc'], fill_value="extrapolate")
f_w = interp1d(df['Height (km)'], df['w_calc']*np.cos(10)-0.16577, fill_value="extrapolate")

fig, axes = plt.subplots(1, 3, figsize=(15, 8), sharey=True)

def plot_comp(ax, ref_col, calc_val, title):
    ax.plot(ref_df[ref_col], ref_df['Height (km)'], 'k-', label='Ref (m/s)')
    ax.plot(calc_val, ref_df['Height (km)'], 'r--', label='Calc (m/s)')
    ax.set_title(title)
    ax.set_xlabel('Velocity (m/s)')
    ax.grid(True)
    ax.legend()

plot_comp(axes[0], 'Zonal(U) (m/s)', f_u(ref_df['Height (km)']), 'Zonal (U)')
plot_comp(axes[1], 'Meridional(V) (m/s)', f_v(ref_df['Height (km)']), 'Meridional (V)')
plot_comp(axes[2], 'Vertical (W) (m/s)', f_w(ref_df['Height (km)']), 'Vertical (W)')

axes[0].set_ylabel('Height (km)')
plt.suptitle(f'Physics-Based Wind Profile (f = {freq_mhz} MHz)')
plt.tight_layout()
plt.savefig(os.path.join(image_path, "final_comparison.png"))
plt.show()