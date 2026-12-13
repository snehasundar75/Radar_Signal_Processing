clear;
clc;
close all;

%% ================================================================
%  USER INPUT
% ================================================================

clear;
clc;
close all;

%% RAW DATA FOLDER

dataFolder = ...
    'C:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing\data2\RAW_data';

%% Select RAW file

[file, path] = uigetfile( ...
    fullfile(dataFolder, '*.raw'), ...
    'Select Radar RAW File');

if isequal(file, 0)
    error('No RAW file selected.');
end

filepath = fullfile(path, file);

fprintf('Selected RAW file:\n%s\n\n', filepath);

%% Official reader

Header = read_raw_data_205mhz(filepath);
%% ================================================================
%  1. READ OFFICIAL RAW FILE
% ================================================================

Header = read_raw_data_205mhz(filepath);

fprintf('\nNumber of beams = %d\n', length(Header));

%% ================================================================
%  2. RUN IME + DBS
% ================================================================

[u, v, w, V_radial, spectra_all, vel_axis] = ...
    calculate_dbs(Header);

%% ================================================================
%  3. WIND SPEED
% ================================================================

wind_speed = sqrt(u.^2 + v.^2);

%% ================================================================
%  4. DISPLAY
% ================================================================

figure;

imagesc(wind_speed);

axis xy;

xlabel('Range Bin');
ylabel('Height / Range Bin');

title('IME Retrieved Horizontal Wind Speed');

colorbar;

%% ================================================================
%  5. PRINT BASIC INFORMATION
% ================================================================

fprintf('\nIME processing completed.\n');

fprintf('Number of range bins = %d\n', ...
        Header(1).m_sNumOfRangeBins);

fprintf('NFFT = %d\n', ...
        Header(1).m_sNFFT);

fprintf('Number of beams = %d\n', ...
        length(Header));
%% ================================================================
%  PLOT RANGE-DOPPLER SPECTRA FOR ALL 5 BEAMS
% ================================================================

figure;

for b = 1:numBeams

    subplot(numBeams,1,b);

    imagesc( ...
        vel_axis, ...
        1:size(Spectra{b},1), ...
        10*log10(Spectra{b} + eps));

    axis xy;

    xlabel('Doppler Velocity (m/s)');
    ylabel('Range Bin');

    title(sprintf('Beam %d: Range-Doppler Spectrum', b));

    colorbar;

end
