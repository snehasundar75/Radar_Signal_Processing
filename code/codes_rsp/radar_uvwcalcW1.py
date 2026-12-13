import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
import os  
import sys
print(f"Current Python version: {sys.version}")

data_directory = r"C:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing" 
image_path= r"C:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing\plots"

def load_beam_data(filename):
    full_path = os.path.join(data_directory, filename)
    return pd.read_csv(full_path)

b1 = load_beam_data("EXP_DBS_CH4_03Jun2021_12_56_06_Beam1_W1_Az_0.00_Oz_0.00.csv").rename(columns={'M1 Mean Doppler (Hz)': 'M1_B1'})
b2 = load_beam_data("EXP_DBS_CH4_03Jun2021_12_56_06_Beam2_W1_Az_90.00_Oz_10.00.csv").rename(columns={'M1 Mean Doppler (Hz)': 'M1_B2'})
b3 = load_beam_data("EXP_DBS_CH4_03Jun2021_12_56_06_Beam3_W1_Az_270.00_Oz_10.00.csv").rename(columns={'M1 Mean Doppler (Hz)': 'M1_B3'})
b4 = load_beam_data("EXP_DBS_CH4_03Jun2021_12_56_06_Beam4_W1_Az_180.00_Oz_10.00.csv").rename(columns={'M1 Mean Doppler (Hz)': 'M1_B4'})
b5 = load_beam_data("EXP_DBS_CH4_03Jun2021_12_56_06_Beam5_W1_Az_0.00_Oz_10.00.csv").rename(columns={'M1 Mean Doppler (Hz)': 'M1_B5'})


df = b1[['Height (km)', 'M1_B1']].merge(b2[['Height (km)', 'M1_B2']], on='Height (km)')
df = df.merge(b3[['Height (km)', 'M1_B3']], on='Height (km)')
df = df.merge(b4[['Height (km)', 'M1_B4']], on='Height (km)')
df = df.merge(b5[['Height (km)', 'M1_B5']], on='Height (km)')

theta = np.deg2rad(10) 
df['u_Hz'] = (df['M1_B2'] - df['M1_B3']) / (2 * np.sin(theta))
df['v_Hz'] = (df['M1_B5'] - df['M1_B4']) / (2 * np.sin(theta))
df['w_Hz'] = df['M1_B1']


ref_heights = np.arange(0.3, 7.1, 0.1)

f_u = interp1d(df['Height (km)'], df['u_Hz'], kind='linear', fill_value="extrapolate")
f_v = interp1d(df['Height (km)'], df['v_Hz'], kind='linear', fill_value="extrapolate")
f_w = interp1d(df['Height (km)'], df['w_Hz'], kind='linear', fill_value="extrapolate")

interp_df = pd.DataFrame({
    'Height_km': ref_heights,
    'u_interp': f_u(ref_heights),
    'v_interp': f_v(ref_heights),
    'w_interp': f_w(ref_heights)
})

plt.figure(figsize=(8, 10))
plt.plot(interp_df['u_interp'], interp_df['Height_km'], label='Zonal (u)', color='blue')
plt.plot(interp_df['v_interp'], interp_df['Height_km'], label='Meridional (v)', color='green')
plt.plot(interp_df['w_interp'], interp_df['Height_km'], label='Vertical (w)', color='red')

plt.title('Interpolated Wind Components (u, v, w)')
plt.xlabel('Velocity Proxy (Hz)')
plt.ylabel('Height (km)')
plt.legend()
plt.grid(True, alpha=0.3)
plt.savefig(os.path.join(image_path, 'interpolated_uvw_plot.png')) # Saves plot in the data folder
plt.show()

interp_df.to_csv(os.path.join(data_directory, "final_interpolated_results.csv"), index=False)