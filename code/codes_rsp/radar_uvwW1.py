import pandas as pd
import matplotlib.pyplot as plt
import os

folder_path = r"C:\Users\sneha\Desktop\SNEHA_S\PROJECTS\Signal_Processing"
image_path = r"C:\Users\sneha\Desktop\SNEHA_S\PROJECTS\Signal_Processing\plots"
filename = "EXP_DBS_CH4_03Jun2021_12_56_06_W1.csv"

full_path = os.path.join(folder_path, filename)

df = pd.read_csv(full_path)

plt.figure(figsize=(8, 10))

plt.plot(df['Zonal(U) (m/s)'], df['Height (km)'], label='Zonal (U)', color='blue')
plt.plot(df['Meridional(V) (m/s)'], df['Height (km)'], label='Meridional (V)', color='green')
plt.plot(df['Vertical (W) (m/s)'], df['Height (km)'], label='Vertical (W)', color='red')


plt.xlabel('Velocity (m/s)')
plt.ylabel('Height (km)')
plt.title('Wind Profile: Zonal, Meridional, and Vertical')
plt.legend()
plt.grid(True, linestyle='--', alpha=0.7)

save_path = os.path.join(image_path, "wind_profile_w1.png")
plt.savefig(save_path)
plt.show()