function sonde = read_radiosonde(filepath)
% READ_RADIOSONDE Parses real radiosonde observation files (Pdt_20Jan2026.txt)
%
% Output struct sonde fields:
%   sonde.altitude_km : Geopotential height in kilometers (strictly unique and ascending)
%   sonde.u           : Zonal wind component (m/s) [Positive = Eastward]
%   sonde.v           : Meridional wind component (m/s) [Positive = Northward]
%   sonde.ws          : Total horizontal wind speed (m/s)
%   sonde.wd          : Wind direction (degrees)
%   sonde.temp        : Temperature (deg C)
%   sonde.pressure    : Pressure (hPa)

    if nargin < 1 || isempty(filepath)
        filepath = 'c:\Users\sneha\Desktop\PROJECTS\Radar_Signal_Processing\data2\20_Jan_2026\Pdt_20Jan2026.txt';
    end

    if ~exist(filepath, 'file')
        error('Radiosonde file not found at: %s', filepath);
    end

    % Read table ignoring warning about modified column headers
    opts = detectImportOptions(filepath, 'FileType', 'text', 'Delimiter', '\t');
    opts.VariableNamingRule = 'preserve';
    tbl = readtable(filepath, opts);

    raw_alt = tbl{:, 10};    % Geopot [m]
    raw_u   = tbl{:, 8};     % Ws U [m/s]
    raw_v   = tbl{:, 9};     % Ws V [m/s]
    raw_ws  = tbl{:, 6};     % Ws [m/s]
    raw_wd  = tbl{:, 7};     % Wd [deg]
    raw_p   = tbl{:, 3};     % P [hPa]
    raw_t   = tbl{:, 4};     % T [deg C]

    % Filter out invalid measurements or NaNs
    valid_idx = ~isnan(raw_alt) & ~isnan(raw_u) & ~isnan(raw_v) & (raw_alt > 0);

    % 1. Separate Ascent Phase: Balloons ascend, burst, and then fall back down.
    % We isolate only the ascending portion up to the balloon burst peak altitude.
    [~, max_alt_idx] = max(raw_alt);
    ascent_mask = valid_idx & ((1:length(raw_alt))' <= max_alt_idx);

    alt_ascent = raw_alt(ascent_mask) / 1000; % Convert meters to kilometers
    u_ascent   = raw_u(ascent_mask);
    v_ascent   = raw_v(ascent_mask);
    ws_ascent  = raw_ws(ascent_mask);
    wd_ascent  = raw_wd(ascent_mask);
    p_ascent   = raw_p(ascent_mask);
    t_ascent   = raw_t(ascent_mask);

    % 2. Enforce Strictly Unique Sample Points for interp1
    % When consecutive seconds record the same altitude, unique() resolves it.
    [unique_alt, uniq_idx] = unique(alt_ascent, 'stable');

    % 3. Sort strictly ascending
    [alt_km, sort_order] = sort(unique_alt, 'ascend');
    uniq_idx = uniq_idx(sort_order);

    u_vals  = u_ascent(uniq_idx);
    v_vals  = v_ascent(uniq_idx);
    ws_vals = ws_ascent(uniq_idx);
    wd_vals = wd_ascent(uniq_idx);
    p_vals  = p_ascent(uniq_idx);
    t_vals  = t_ascent(uniq_idx);

    % Package into clean output struct
    sonde.altitude_km = alt_km;
    sonde.u           = u_vals;
    sonde.v           = v_vals;
    sonde.ws          = ws_vals;
    sonde.wd          = wd_vals;
    sonde.pressure    = p_vals;
    sonde.temp        = t_vals;
    sonde.filepath    = filepath;
    
    fprintf('Loaded Radiosonde data: %d strictly unique altitude points spanning %.2f to %.2f km\n', ...
        length(alt_km), alt_km(1), alt_km(end));
end
