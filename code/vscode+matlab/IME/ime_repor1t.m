% ime_report.m
% 
% Generates a high-quality 3-panel scientific report figure for a single beam:
%   (a) Original Raw Spectrum (with DC clutter and noise)
%   (b) After IME (Preprocessed with Computed & Reference Traces overlaid)
%   (c) Adaptive Windows shown at each range bin with white bounding boxes

clear; clc; close all;

% Add subfolders to MATLAB path
addpath(genpath(fileparts(mfilename('fullpath'))));

%% 1. Configuration
raw_filepath = 'C:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing\data2\Radar_data\19_Jan_2026\EXP_DBS_CH4_19Jan2026_13_56_22.raw';

% Select which beam to inspect (1 = Vertical, 2 = North, 3 = East, 4 = South, 5 = West)
target_beam_num = 3; % East beam (exhibits clear Doppler shift curvature)
beam_names = ["Vertical", "North", "East", "South", "West"];

%% 2. Load Raw Data
disp('1. Reading RAW binary data...');
Header = read_raw_data_205mhz(raw_filepath);
if isempty(Header), error('Failed to load raw data.'); end

numRangeBins = Header(1).m_sNumOfRangeBins;
delta_R = 299792458 * Header(1).m_fBaudLength_us * 1e-6 / 2;
altitudes = (0:(numRangeBins-1)) * delta_R;

% Load Reference .uvw file for altitude calibration and reference traces
[data_dir, base_name, ~] = fileparts(raw_filepath);
uvw_filepath = fullfile(data_dir, [base_name, '_W1.uvw']);
if exist(uvw_filepath, 'file')
    ref_table = readtable(uvw_filepath, 'FileType', 'text');
    altitudes = ref_table{:, 1}' * 1000; % Calibrated altitudes in meters
end
alt_km = altitudes / 1000; % Convert to km for display
delta_alt = (alt_km(end) - alt_km(1)) / (numRangeBins - 1);

%% 3. Identify and Process the Target Beam
disp(['2. Processing Beam ', num2str(target_beam_num), ' (', char(beam_names(target_beam_num)), ')...']);

% Identify beams by Azimuth/Zenith
idx_map = zeros(5, 1);
for b = 1:length(Header)
    az = mod(Header(b).m_fAzimuth, 360);
    oz = Header(b).m_fOffZenith;
    if abs(oz) < 1e-6, idx_map(1) = b; % Vertical
    elseif abs(az - 0) < 1e-6, idx_map(2) = b; % North
    elseif abs(az - 90) < 1e-6, idx_map(3) = b; % East
    elseif abs(az - 180) < 1e-6, idx_map(4) = b; % South
    elseif abs(az - 270) < 1e-6, idx_map(5) = b; % West
    end
end

actual_beam_idx = idx_map(target_beam_num);
beam = Header(actual_beam_idx);

% 1. Compute Raw Spectrum
beam = ime_compute_spectra(beam);
vel_axis = calculate_velocity_axis(beam);
P_raw = beam.spectra;

% 2. Step A: Preprocessing (Clutter removal, smoothing, HS noise subtraction)
[Pclean, noise] = ime_preprocess(beam);

% 3. Step B: Adaptive Windows & Prospective Peak Candidates
total_bandwidth = max(vel_axis) - min(vel_axis);
half_width = (0.20 * total_bandwidth) / 2; % 20% window constraint

w_lower = zeros(numRangeBins, 1);
w_upper = zeros(numRangeBins, 1);
w_center = zeros(numRangeBins, 1);

prev_vel = NaN;
for r = 1:numRangeBins
    if r == 1
        [~, p_idx] = max(Pclean(r, :));
        center_vel = vel_axis(p_idx);
    else
        center_vel = prev_vel;
    end
    w_center(r) = center_vel;
    w_lower(r) = center_vel - half_width;
    w_upper(r) = center_vel + half_width;
    
    % Candidate extraction for tracking window center
    idx_win = find(vel_axis >= w_lower(r) & vel_axis <= w_upper(r));
    if ~isempty(idx_win)
        [~, loc] = max(Pclean(r, idx_win));
        prev_vel = vel_axis(idx_win(loc));
    end
end

candidates = ime_adaptive_windows(Pclean, noise, vel_axis);

% 4. Step C: Profile Tracing (Dynamic Programming)
profile = ime_profile_tracing(candidates, beam.m_fOffZenith, delta_R);
V_radial = [profile.velocity];

% 5. Load Legacy Reference Trace (.mmts file)
ref_M1 = NaN(1, numRangeBins);
lambda = 299792458 / 205e6;
search_pattern = sprintf('%s_Beam%d_*.mmts', base_name, actual_beam_idx);
matched_file = dir(fullfile(data_dir, search_pattern));
if ~isempty(matched_file)
    mmts_path = fullfile(matched_file(1).folder, matched_file(1).name);
    mmts_table = readtable(mmts_path, 'FileType', 'text');
    m1_hz = mmts_table{:, 3};
    ref_M1 = -(lambda * m1_hz / 2)'; % Converted to m/s with sign correction
end

%% 4. Normalize Spectra for Visualization
P_raw_smoothed = movmean(P_raw, 5, 2);
S_raw_db = 10 * log10(P_raw_smoothed / max(P_raw_smoothed(:)) + 1e-12);

Pclean_smoothed = movmean(Pclean, 5, 2);
S_clean_db = 10 * log10(Pclean_smoothed / max(Pclean_smoothed(:)) + 1e-12);

%% 5. Generate the 3-Panel Scientific Figure
disp('3. Generating 3-Panel Report Figure...');
figure('Position', [100, 100, 1500, 500], 'Name', 'IME Analysis Report');

vel_limits = [-8, 8]; % Atmospheric velocity display range

% -------------------------------------------------------------
% Panel (a): Original Raw Spectrum
% -------------------------------------------------------------
subplot(1, 3, 1);
imagesc(vel_axis, alt_km, S_raw_db);
set(gca, 'YDir', 'normal'); % 0 at bottom, increasing upwards
colormap(gca, 'parula');
xlim(vel_limits);
xlabel('Doppler velocity (m/s)');
ylabel('Altitude (km)');
title('(a) Original Raw Spectrum');

% -------------------------------------------------------------
% Panel (b): Processed Spectrum with IME Traces
% -------------------------------------------------------------
subplot(1, 3, 2);
imagesc(vel_axis, alt_km, S_clean_db);
hold on;
set(gca, 'YDir', 'normal');
colormap(gca, 'parula');

% Plot Computed IME Trace (Solid Black) and Legacy Reference (Red)
plot(V_radial, alt_km, 'k-', 'LineWidth', 2, 'DisplayName', 'computed');
if any(~isnan(ref_M1))
    plot(ref_M1, alt_km, 'r-', 'LineWidth', 1.5, 'DisplayName', 'ref');
end
xlim(vel_limits);
xlabel('Doppler velocity (m/s)');
ylabel('Altitude (km)');
title('(b) Processed Spectrum with Traces');
legend('computed', 'ref', 'Location', 'northeast');

% -------------------------------------------------------------
% Panel (c): Adaptive Search Windows per Range Bin
% -------------------------------------------------------------
subplot(1, 3, 3);
imagesc(vel_axis, alt_km, S_clean_db);
hold on;
set(gca, 'YDir', 'normal');
colormap(gca, 'parula');

% Draw white adaptive bounding boxes at each range bin
for r = 1:numRangeBins
    if ~isnan(w_center(r))
        box_w = w_upper(r) - w_lower(r);
        box_x = w_lower(r);
        box_y = alt_km(r) - delta_alt/2;
        
        % Draw semi-transparent white bounding rectangle
        rectangle('Position', [box_x, box_y, box_w, delta_alt], ...
                  'EdgeColor', [1 1 1 0.75], 'LineWidth', 0.8);
    end
end

% Overlay Computed and Reference traces on top of windows
plot(V_radial, alt_km, 'k-', 'LineWidth', 2, 'DisplayName', 'computed');
if any(~isnan(ref_M1))
    plot(ref_M1, alt_km, 'r-', 'LineWidth', 1.5, 'DisplayName', 'ref');
end

xlim(vel_limits);
xlabel('Doppler velocity (m/s)');
ylabel('Altitude (km)');
title('(c) Adaptive Windows per Range Bin');
legend('computed', 'ref', 'Location', 'northeast');

% Add colorbar on the rightmost panel
cb = colorbar;
cb.Label.String = 'Normalized Power (dB)';

sgtitle(sprintf('IME Pipeline Analysis - %s Beam', beam_names(target_beam_num)), ...
        'FontSize', 14, 'FontWeight', 'bold');

disp('Report Figure Successfully Generated!');
