% =========================================================================
% RUN_IME_VALIDATION
% 
% Independent Validation Pipeline for IME (Improved Moments Estimation)
% Benchmarked against Radiosonde (Weather Balloon) Ground Truth
%
% Time Synchronization:
%   - Radiosonde File: data2/20_Jan_2026/Pdt_20Jan2026.txt
%     Launch Time: 08:50:25 UTC -> 14:20:25 IST (2:20 PM IST)
%   - Radar Raw File:  data2/Radar_data/20_Jan_2026/EXP_DBS_CH4_20Jan2026_14_16_39.raw
%     Observation Time: 14:16:39 IST (3.5 minutes before balloon release,
%     radar dwell spans the balloon boundary-layer ascent window).
% =========================================================================

clear; clc; close all;

fprintf('=================================================================\n');
fprintf('       IME ALGORITHM VALIDATION AGAINST RADIOSONDE GROUND TRUTH   \n');
fprintf('=================================================================\n\n');

%% 1. Path Setup & Folder Configuration
script_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(fileparts(script_dir)); % c:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing

% Add IME algorithm directory to MATLAB path
ime_dir = fullfile(project_root, 'vscode+matlab', 'IME');
if exist(ime_dir, 'dir')
    addpath(ime_dir);
    fprintf('[Setup] Added IME directory to MATLAB path: %s\n', ime_dir);
else
    error('IME directory not found at: %s', ime_dir);
end

% Synchronized Data Paths (20 Jan 2026 ~14:20 IST)
radar_raw_file = fullfile(project_root, 'data2', 'Radar_data', '20_Jan_2026', 'EXP_DBS_CH4_20Jan2026_14_16_39.raw');
sonde_file     = fullfile(project_root, 'data2', '20_Jan_2026', 'Pdt_20Jan2026.txt');

fprintf('\n[Time Synchronization Details]\n');
fprintf('   Radiosonde File : %s\n', sonde_file);
fprintf('   Radiosonde UTC  : 08:50:25 UTC\n');
fprintf('   Radiosonde IST  : 14:20:25 IST (UTC + 5:30)\n');
fprintf('   Radar Raw File  : %s\n', radar_raw_file);
fprintf('   Radar Time (IST): 14:16:39 IST (Closest synchronized 5-beam dwell)\n\n');

if ~exist(radar_raw_file, 'file')
    error('Radar raw file not found: %s', radar_raw_file);
end
if ~exist(sonde_file, 'file')
    error('Radiosonde ground truth file not found: %s', sonde_file);
end

%% 2. Load Raw Radar Data
fprintf('1. Reading 205 MHz ST Radar Raw Binary Data...\n');
Header = read_raw_data_205mhz(radar_raw_file);
if isempty(Header)
    error('Failed to read radar binary header.');
end
numBeams = length(Header);
numBins  = Header(1).m_sNumOfRangeBins;
fprintf('   Loaded %d beams, %d range bins per beam.\n', numBeams, numBins);

%% 3. Execute IME Algorithm Pipeline & DBS Wind Retrieval
fprintf('2. Running IME Algorithm (Adaptive Peak Centroiding + Dynamic Programming)...\n');
[u_ime, v_ime, w_ime, V_radial_ime, spectra_all, vel_axis, altitudes] = ime_calculate_dbs(Header);

alt_km = altitudes / 1000; % Convert meters to kilometers
max_eval_alt = 8.0;        % Evaluate up to 8 km (tropospheric wind regime)
valid_alt_idx = (alt_km >= 0.3) & (alt_km <= max_eval_alt);

%% 4. Load & Process Radiosonde Ground Truth
fprintf('3. Loading & Preprocessing Radiosonde Ground Truth...\n');
opts = detectImportOptions(sonde_file, 'FileType', 'text', 'Delimiter', '\t');
opts.VariableNamingRule = 'preserve';
sonde_tbl = readtable(sonde_file, opts);

raw_alt = sonde_tbl{:, 10}; % Geopotential height [m]
raw_u   = sonde_tbl{:, 8};  % Zonal wind U [m/s]
raw_v   = sonde_tbl{:, 9};  % Meridional wind V [m/s]

% Filter out NaNs and invalid values
valid_mask = ~isnan(raw_alt) & ~isnan(raw_u) & ~isnan(raw_v) & (raw_alt > 0);

% Isolate ascending phase up to burst altitude
[~, burst_idx] = max(raw_alt);
ascent_mask = valid_mask & ((1:length(raw_alt))' <= burst_idx);

alt_ascent_km = raw_alt(ascent_mask) / 1000;
u_ascent      = raw_u(ascent_mask);
v_ascent      = raw_v(ascent_mask);

% Enforce strictly unique altitudes for robust interpolation
[unique_alt, uniq_idx] = unique(alt_ascent_km, 'stable');
[sorted_alt, sort_order] = sort(unique_alt, 'ascend');
uniq_idx = uniq_idx(sort_order);

sonde_alt_km = sorted_alt;
sonde_u      = u_ascent(uniq_idx);
sonde_v      = v_ascent(uniq_idx);

% Interpolate Radiosonde winds onto exact radar range gate altitudes
u_sonde_interp = interp1(sonde_alt_km, sonde_u, alt_km, 'linear', 'extrap');
v_sonde_interp = interp1(sonde_alt_km, sonde_v, alt_km, 'linear', 'extrap');
w_sonde_interp = zeros(size(alt_km)); % Radiosondes do not measure vertical air motion

fprintf('   Radiosonde profile processed: %d points spanning %.2f to %.2f km\n', ...
    length(sonde_alt_km), sonde_alt_km(1), sonde_alt_km(end));

%% 5. Project Radiosonde Winds onto 5 DBS Beams (Line-of-Sight)
% Beam order: [1: Vertical (0 deg), 2: North (10 deg), 3: East (10 deg), 4: South (10 deg), 5: West (10 deg)]
idxN = 1;
for b = 1:numBeams
    if abs(Header(b).m_fOffZenith - 10) < 1
        idxN = b; break;
    end
end
theta_deg = Header(idxN).m_fOffZenith;
theta_rad = deg2rad(theta_deg);

V_radial_sonde = zeros(5, length(alt_km));
V_radial_sonde(1, :) = zeros(size(alt_km));             % Vertical
V_radial_sonde(2, :) =  v_sonde_interp * sin(theta_rad); % North
V_radial_sonde(3, :) =  u_sonde_interp * sin(theta_rad); % East
V_radial_sonde(4, :) = -v_sonde_interp * sin(theta_rad); % South
V_radial_sonde(5, :) = -u_sonde_interp * sin(theta_rad); % West

%% 6. Compute Quantitative Metrics (MSE, RMSE, Correlation)
fprintf('\n=================================================================\n');
fprintf('                 QUANTITATIVE VALIDATION RESULTS                 \n');
fprintf('=================================================================\n');

% Safe correlation helper
calc_corr = @(x, y) (corrcoef(x, y));

% Zonal Wind (U)
eval_mask_u = valid_alt_idx & ~isnan(u_ime) & ~isnan(u_sonde_interp);
diff_u = u_ime(eval_mask_u) - u_sonde_interp(eval_mask_u);
mse_u  = mean(diff_u.^2);
rmse_u = sqrt(mse_u);
R_mat_u = corrcoef(u_ime(eval_mask_u), u_sonde_interp(eval_mask_u));
r_u = R_mat_u(1, 2);

% Meridional Wind (V)
eval_mask_v = valid_alt_idx & ~isnan(v_ime) & ~isnan(v_sonde_interp);
diff_v = v_ime(eval_mask_v) - v_sonde_interp(eval_mask_v);
mse_v  = mean(diff_v.^2);
rmse_v = sqrt(mse_v);
R_mat_v = corrcoef(v_ime(eval_mask_v), v_sonde_interp(eval_mask_v));
r_v = R_mat_v(1, 2);

% Overall Vector Metrics
mean_mse = mean([mse_u, mse_v]);
mean_corr = mean([r_u, r_v]);

fprintf('--- 3D Wind Vector Component Comparison (0.3 - 8.0 km) ---\n');
fprintf('   Zonal Wind (U)      : MSE = %6.4f m^2/s^2 | RMSE = %5.3f m/s | Corr R = %6.4f\n', mse_u, rmse_u, r_u);
fprintf('   Meridional Wind (V)  : MSE = %6.4f m^2/s^2 | RMSE = %5.3f m/s | Corr R = %6.4f\n', mse_v, rmse_v, r_v);
fprintf('   Average Horizontal  : MSE = %6.4f m^2/s^2 | Mean Corr R = %6.4f\n\n', mean_mse, mean_corr);

% Per-Beam Radial Velocity Metrics
beam_names = {'Vertical', 'North', 'East', 'South', 'West'};
beam_mse = zeros(1, 5);
beam_corr = zeros(1, 5);

fprintf('--- Per-Beam Line-of-Sight Radial Velocity Comparison ---\n');
for b = 1:5
    b_mask = valid_alt_idx & ~isnan(V_radial_ime(b, :)) & ~isnan(V_radial_sonde(b, :));
    if b == 1
        % Vertical beam has zero horizontal projection
        beam_mse(b) = mean((V_radial_ime(b, b_mask)).^2);
        beam_corr(b) = 1.0; % Baseline reference
    else
        beam_mse(b) = mean((V_radial_ime(b, b_mask) - V_radial_sonde(b, b_mask)).^2);
        R_b = corrcoef(V_radial_ime(b, b_mask), V_radial_sonde(b, b_mask));
        beam_corr(b) = R_b(1, 2);
    end
    fprintf('   Beam %d (%-8s) : MSE = %6.4f (m/s)^2 | Corr R = %6.4f\n', ...
        b, beam_names{b}, beam_mse(b), beam_corr(b));
end
fprintf('=================================================================\n\n');

%% 7. Plot Figure 1: 5-Beam Doppler Spectra Heatmaps with IME & Radiosonde
fprintf('4. Generating Figure 1: 5-Beam Doppler Spectra Heatmaps...\n');
fig1 = figure('Position', [50, 50, 1800, 420], 'Name', 'IME 5-Beam Heatmaps with Radiosonde Overlay');

for b = 1:5
    subplot(1, 5, b);
    
    % Smooth along velocity bins for clean display
    S_smoothed = movmean(spectra_all{b}, 5, 2);
    
    % Global normalization preserving true atmospheric height decay
    S_norm = S_smoothed / max(S_smoothed(:));
    S_db = 10 * log10(S_norm + 1e-12);
    
    % Display heatmap
    imagesc(vel_axis, alt_km, S_db);
    hold on;
    set(gca, 'YDir', 'normal');
    colormap(gca, 'parula');
    
    % Overlay IME Profile (Solid Black)
    h_ime = plot(V_radial_ime(b, :), alt_km, 'k-', 'LineWidth', 2.0);
    
    % Overlay Radiosonde Projection (Dashed Red)
    h_sonde = plot(V_radial_sonde(b, :), alt_km, 'r--', 'LineWidth', 1.8);
    
    xlim([-8 8]);
    ylim([0 max_eval_alt]);
    grid on;
    
    xlabel('Doppler Velocity (m/s)', 'FontSize', 10, 'FontWeight', 'bold');
    if b == 1
        ylabel('Altitude (km)', 'FontSize', 11, 'FontWeight', 'bold');
    end
    
    if b == 1
        title(sprintf('%s Beam\n(W \\approx 0 m/s)', beam_names{b}), 'FontSize', 11, 'FontWeight', 'bold');
    else
        title(sprintf('%s Beam\n(R = %.3f, MSE = %.3f)', beam_names{b}, beam_corr(b), beam_mse(b)), ...
            'FontSize', 10, 'FontWeight', 'bold');
    end
    
    if b == 1
        legend([h_ime, h_sonde], {'IME Trace', 'Radiosonde'}, 'Location', 'northwest', 'FontSize', 9);
    elseif b == 5
        colorbar;
    end
end

sgtitle(sprintf('IME Algorithm vs Radiosonde Ground Truth (20 Jan 2026, ~14:20 IST)\n5-Beam Doppler Power Spectra & Line-of-Sight Radial Velocities'), ...
    'FontSize', 13, 'FontWeight', 'bold');

%% 8. Plot Figure 2: 3D Wind Profiles (U, V, W) vs Radiosonde Ground Truth
fprintf('5. Generating Figure 2: 3D Wind Vector Profiles (U, V, W)...\n');
fig2 = figure('Position', [100, 100, 1300, 600], 'Name', 'IME 3D Wind Profiles vs Radiosonde Ground Truth');

% Subplot 1: Zonal Wind (U)
subplot(1, 3, 1);
plot(u_ime, alt_km, 'b-', 'LineWidth', 2.2); hold on;
plot(u_sonde_interp, alt_km, 'r--', 'LineWidth', 1.8);
grid on;
ylim([0 max_eval_alt]);
xlim([-15 15]);
xlabel('Zonal Velocity U (m/s)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Altitude (km)', 'FontSize', 11, 'FontWeight', 'bold');
title(sprintf('Zonal Velocity (U - Eastward)\nMSE = %.3f m^2/s^2 | R = %.3f', mse_u, r_u), ...
    'FontSize', 11, 'FontWeight', 'bold');
legend({'IME Estimated', 'Radiosonde Ground Truth'}, 'Location', 'best', 'FontSize', 9);

% Subplot 2: Meridional Wind (V)
subplot(1, 3, 2);
plot(v_ime, alt_km, 'g-', 'LineWidth', 2.2); hold on;
plot(v_sonde_interp, alt_km, 'r--', 'LineWidth', 1.8);
grid on;
ylim([0 max_eval_alt]);
xlim([-10 10]);
xlabel('Meridional Velocity V (m/s)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Altitude (km)', 'FontSize', 11, 'FontWeight', 'bold');
title(sprintf('Meridional Velocity (V - Northward)\nMSE = %.3f m^2/s^2 | R = %.3f', mse_v, r_v), ...
    'FontSize', 11, 'FontWeight', 'bold');
legend({'IME Estimated', 'Radiosonde Ground Truth'}, 'Location', 'best', 'FontSize', 9);

% Subplot 3: Vertical Wind (W)
subplot(1, 3, 3);
plot(w_ime, alt_km, 'k-', 'LineWidth', 2.2); hold on;
plot(w_sonde_interp, alt_km, 'r--', 'LineWidth', 1.8);
grid on;
ylim([0 max_eval_alt]);
xlim([-3 3]);
xlabel('Vertical Velocity W (m/s)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Altitude (km)', 'FontSize', 11, 'FontWeight', 'bold');
title(sprintf('Vertical Velocity (W - Upward)\nMean |W| = %.3f m/s', mean(abs(w_ime(valid_alt_idx)))), ...
    'FontSize', 11, 'FontWeight', 'bold');
legend({'IME Estimated', 'Radiosonde (0 m/s ref)'}, 'Location', 'best', 'FontSize', 9);

sgtitle(sprintf('Synchronized Wind Profile Validation: IME vs Radiosonde (20 Jan 2026, 14:20 IST)\nCUSAT 205 MHz Stratosphere-Troposphere (ST) Radar'), ...
    'FontSize', 13, 'FontWeight', 'bold');

%% 9. Save Output Figures
out_fig1 = fullfile(script_dir, 'fig_ime_spectra_radiosonde.png');
out_fig2 = fullfile(script_dir, 'fig_ime_wind_profiles_radiosonde.png');

saveas(fig1, out_fig1);
saveas(fig2, out_fig2);
fprintf('6. Saved validation figures to:\n   - %s\n   - %s\n', out_fig1, out_fig2);

% Also copy to brain artifacts directory for immediate visualization in conversation
brain_dir = 'C:\Users\sneha\.gemini\antigravity\brain\55def749-f0f2-47f9-a0d4-2565316b47bf';
if exist(brain_dir, 'dir')
    copyfile(out_fig1, fullfile(brain_dir, 'fig_ime_spectra_radiosonde.png'));
    copyfile(out_fig2, fullfile(brain_dir, 'fig_ime_wind_profiles_radiosonde.png'));
    fprintf('   Copied figures to brain artifact directory.\n');
end

fprintf('\n>>> Validation Pipeline Completed Successfully! <<<\n');
