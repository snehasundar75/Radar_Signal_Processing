% ime_main.m
% 
% Master runner script for the Improved Moments Estimation (IME) Pipeline.

clear; clc; close all;

%% 1. Configuration
raw_filepath = 'c:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing\data2\RAW_data\EXP_DBS_CH4_29Jul2026_19_18_44.raw';

%% 2. Load Raw Data
disp('1. Reading RAW binary data...');
Header = read_raw_data_205mhz(raw_filepath);
if isempty(Header), error('Failed to load raw data.'); end


%% 3. Run the IME Pipeline & DBS Wind Retrieval
disp('2. Running IME Algorithm and calculating DBS U, V, W...');
[u, v, w, V_radial, spectra_all, vel_axis, altitudes] = ime_calculate_dbs(Header);


%% 4. Load Legacy Data (UVW and 5-Beam MMTS)
disp('3. Loading Legacy Reference Data (.uvw and .mmts)...');
u_ref = []; v_ref = []; w_ref = [];
ref_V_radial = zeros(5, length(altitudes));

[data_dir, base_name, ~] = fileparts(raw_filepath);
uvw_filepath = fullfile(data_dir, [base_name, '_W1.uvw']);

% Load UVW Vectors
if exist(uvw_filepath, 'file')
    ref_table = readtable(uvw_filepath, 'FileType', 'text');
    altitudes = ref_table{:, 1}' * 1000; % Align altitude axis using calibrated heights
    u_ref = ref_table{:, 2};
    v_ref = ref_table{:, 3};
    w_ref = ref_table{:, 4};
end

% Load 5 Individual Beam MMTS Files
% We must identify the beams to match [V, N, E, S, W] plotting order
idxV = []; idxN = []; idxE = []; idxS = []; idxW = [];
for b = 1:length(Header)
    az = mod(Header(b).m_fAzimuth, 360); oz = Header(b).m_fOffZenith;
    if abs(oz) < 1e-6, idxV = b;
    elseif abs(az - 0) < 1e-6, idxN = b;
    elseif abs(az - 90) < 1e-6, idxE = b;
    elseif abs(az - 180) < 1e-6, idxS = b;
    elseif abs(az - 270) < 1e-6, idxW = b;
    end
end
beams = [idxV, idxN, idxE, idxS, idxW];

lambda = 299792458 / 205e6; % Wavelength

for i = 1:5
    b = beams(i);
    search_pattern = sprintf('%s_Beam%d_*.mmts', base_name, b);
    matched_file = dir(fullfile(data_dir, search_pattern));
    
    if ~isempty(matched_file)
        mmts_path = fullfile(matched_file(1).folder, matched_file(1).name);
        mmts_table = readtable(mmts_path, 'FileType', 'text');
        
        m1_hz = mmts_table{:, 3}; % Extract Mean Doppler in Hz
        m1_ms = lambda * m1_hz / 2; % Convert Hz to m/s
        m1_ms = -m1_ms; 
        
        ref_V_radial(i, :) = m1_ms';
    end
end


%% 5. Plot the Final Results
disp('4. Generating Heatmaps and 3D Wind Profile plots...');

ime_plot_results(u, v, w, V_radial, spectra_all, vel_axis, altitudes, u_ref, v_ref, w_ref, ref_V_radial);

disp('   IME Processing Successfully Finished!');
