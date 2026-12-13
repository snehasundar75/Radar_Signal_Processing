% plot_single_bin_spectrum.m
% 
% Plots the 1D Doppler power spectrum of a single range bin showing:
% 1. Raw spectrum with DC ground clutter spike
% 2. Clutter-removed and smoothed spectrum
% 3. Hildebrand-Sekhon noise floor threshold
% 4. Final preprocessed signal (Pclean) ready for moment estimation

clear; clc; close all;

%% 1. Configuration
raw_filepath = 'c:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing\data2\RAW_data\EXP_DBS_CH4_29Jul2026_16_16_17.raw';

% Select which beam to inspect (e.g., Beam 3 = East)
beam_idx = 3; 

% Select a range bin with a strong, clear wind echo (Bin 45 is approx. ~2.0 km)
target_bin = 50; 

%% 2. Load and Compute Raw Spectrum
Header = read_raw_data_205mhz(raw_filepath);
beam = Header(beam_idx);
beam = ime_compute_spectra(beam);
vel_axis = calculate_velocity_axis(beam);

% Altitude of this specific range bin
delta_R = 299792458 * beam.m_fBaudLength_us * 1e-6 / 2;
height_km = (target_bin - 1) * delta_R / 1000;

%% 3. Extract Signals at the Selected Range Bin
P_raw = beam.spectra(target_bin, :);

% Step A1: Clutter Removal
[num_bins, nfft] = size(beam.spectra);
dc_idx = floor(nfft / 2) + 1;
P_clutter_removed = P_raw;
left_val = P_raw(dc_idx - 2);
right_val = P_raw(dc_idx + 2);
avg_val = (left_val + right_val) / 2;
P_clutter_removed((dc_idx-1):(dc_idx+1)) = avg_val;

% Step A2: 5-Point Smoothing
P_smoothed = movmean(P_clutter_removed, 5);

% Step A3: Hildebrand-Sekhon Noise Level
[Pclean, noise_all] = ime_preprocess(beam);
noise_level = noise_all(target_bin);
P_final_clean = Pclean(target_bin, :);

%% 4. Convert to Logarithmic Decibel (dB) Scale
P_raw_db = 10 * log10(P_raw + 1e-12);
P_smoothed_db = 10 * log10(P_smoothed + 1e-12);
noise_db = 10 * log10(noise_level + 1e-12);
P_clean_db = 10 * log10(P_final_clean + 1e-12);

%% 5. Plot the 1D Comparison for Your Guide
figure('Position', [200, 150, 1100, 600], 'Name', ' ');

% Subplot 1: Raw vs Clutter-Removed + Smoothed
subplot(2, 1, 1);
plot(vel_axis, P_raw_db, 'Color', [0.7 0.7 0.7], 'LineWidth', 1.2, 'DisplayName', 'Raw Spectrum ');
hold on;
plot(vel_axis, P_smoothed_db, 'b-', 'LineWidth', 1.8, 'DisplayName', ' ');
yline(noise_db, 'r--', 'LineWidth', 1.5, 'DisplayName', sprintf('HS Noise Floor (%.1f dB)', noise_db));
xlim([-10, 10]);
grid on;
xlabel('Doppler Velocity (m/s)');
ylabel('Power (dB)');
title(sprintf('Doppler Power Spectrum at Altitude = %.2f km (Range Bin %d)', height_km, target_bin), 'FontSize', 12);
legend('Location', 'northeast');

% Subplot 2: Final Noise-Subtracted Spectrum (Pclean)
subplot(2, 1, 2);
plot(vel_axis, P_clean_db, 'k-', 'LineWidth', 2, 'DisplayName', 'Clean Spectrum (P_{clean} = max(P - Noise, 0))');
xlim([-10, 10]);
grid on;
xlabel('Doppler Velocity (m/s)');
ylabel('Power (dB)');
title('After Hildebrand-Sekhon Noise Subtraction', 'FontSize', 12);
legend('Location', 'northeast');

sgtitle('Doppler Spectrum', 'FontWeight', 'bold', 'FontSize', 14);