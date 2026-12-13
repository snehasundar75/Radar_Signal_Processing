function [u, v, w, V_radial, spectra_all, vel_axis] = calculate_dbs(Header)
% calculate_dbs
%
% Runs the complete IME pipeline for each beam and performs
% Doppler Beam Swinging wind retrieval.
%
% Input:
%   Header : array of RadarData205 objects
%
% Output:
%   u, v, w : wind components [m/s]
%   V_radial : radial velocity for each beam
%   spectra_all : processed spectra
%   vel_axis : Doppler velocity axis

    numBeams = length(Header);

    numRangeBins = Header(1).m_sNumOfRangeBins;

    V_radial = NaN(numBeams, numRangeBins);

    spectra_all = cell(numBeams, 1);

    % =============================================================
    % Process each beam
    % =============================================================

    for b = 1:numBeams

        beam = Header(b);

        % ---------------------------------------------------------
        % Spectrum generation
        % ---------------------------------------------------------

        beam = ime_compute_spectra(beam);

        % ---------------------------------------------------------
        % Velocity axis
        % ---------------------------------------------------------

        vel_axis = calculate_velocity_axis(beam);

        % ---------------------------------------------------------
        % IME preprocessing
        % ---------------------------------------------------------

        [Pclean, noise] = ime_preprocess(beam);

        % ---------------------------------------------------------
        % Adaptive peak selection
        % ---------------------------------------------------------

        candidates = ime_adaptive_windows( ...
            Pclean, noise, vel_axis);

        % ---------------------------------------------------------
        % Profile tracing
        % ---------------------------------------------------------

        delta_R = 299792458 * ...
                  beam.m_fBaudLength_us * 1e-6 / 2;

        profile = ime_profile_tracing( ...
            candidates, ...
            beam.m_fOffZenith, ...
            delta_R);

        % ---------------------------------------------------------
        % Extract selected velocity
        % ---------------------------------------------------------

        for r = 1:numRangeBins

            if ~isnan(profile(r).velocity)

                V_radial(b,r) = profile(r).velocity;

            end

        end

        spectra_all{b} = Pclean;

    end

    % =============================================================
    % Identify beams
    % =============================================================

    idxV = [];
    idxN = [];
    idxE = [];
    idxS = [];
    idxW = [];

    for b = 1:numBeams

        az = mod(Header(b).m_fAzimuth, 360);
        oz = Header(b).m_fOffZenith;

        if abs(oz) < 1e-6

            idxV = b;

        elseif abs(az - 0) < 1e-6

            idxN = b;

        elseif abs(az - 90) < 1e-6

            idxE = b;

        elseif abs(az - 180) < 1e-6

            idxS = b;

        elseif abs(az - 270) < 1e-6

            idxW = b;

        end

    end

    % =============================================================
    % Check beam availability
    % =============================================================

    if isempty(idxV) || isempty(idxN) || ...
       isempty(idxE) || isempty(idxS)

        error('Required DBS beams were not found.');

    end

    theta = Header(idxN).m_fOffZenith;

    % =============================================================
    % DBS equations
    %
    % Radial velocity:
    %
    % V_N =  u sin(theta) + w cos(theta)
    % V_S = -u sin(theta) + w cos(theta)
    %
    % V_E =  v sin(theta) + w cos(theta)
    % V_W = -v sin(theta) + w cos(theta)
    %
    % =============================================================

    u = (V_radial(idxN,:) - ...
         V_radial(idxS,:)) ./ ...
        (2*sind(theta));

    v = (V_radial(idxE,:) - ...
         V_radial(idxW,:)) ./ ...
        (2*sind(theta));

    w = V_radial(idxV,:);

end