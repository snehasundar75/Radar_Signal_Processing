function [u, v, w, V_radial, spectra_all, vel_axis, altitudes] = ime_calculate_dbs(Header)
% IME_CALCULATE_DBS Orchestrates the IME pipeline across all beams and retrieves UVW.

    numBeams = length(Header);
    numRangeBins = Header(1).m_sNumOfRangeBins;
    V_radial = NaN(numBeams, numRangeBins);
    spectra_all = cell(numBeams, 1);
    
    delta_R = 299792458 * Header(1).m_fBaudLength_us * 1e-6 / 2;
    altitudes = (0:(numRangeBins-1)) * delta_R;

    % =============================================================
    % Process each beam through the IME Pipeline
    % =============================================================
    for b = 1:numBeams
        beam = Header(b);

        % 1. Spectrum generation
        beam = ime_compute_spectra(beam);

        % 2. Velocity axis
        vel_axis = calculate_velocity_axis(beam);

        % 3. Preprocessing (Step A)
        [Pclean, noise] = ime_preprocess(beam);
        spectra_all{b} = Pclean;

        % 4. Adaptive peak selection (Step B)
        candidates = ime_adaptive_windows(Pclean, noise, vel_axis);

        % 5. Profile tracing (Step C)
        beam_delta_R = 299792458 * beam.m_fBaudLength_us * 1e-6 / 2;
        profile = ime_profile_tracing(candidates, beam.m_fOffZenith, beam_delta_R);

        % 6. Extract finalized radial velocity
        for r = 1:numRangeBins
            if ~isnan(profile(r).velocity)
                V_radial(b, r) = profile(r).velocity;
            end
        end

        % Option 2: Fill isolated NaN gaps across altitude bins for continuous profile
        if any(~isnan(V_radial(b, :)))
            V_radial(b, :) = fillmissing(V_radial(b, :), 'linear', 'EndValues', 'nearest');
        end
    end

    % =============================================================
    % Identify beams by Azimuth and Zenith
    % =============================================================
    idxV = []; idxN = []; idxE = []; idxS = []; idxW = [];
    for b = 1:numBeams
        az = mod(Header(b).m_fAzimuth, 360);
        oz = Header(b).m_fOffZenith;
        
        if abs(oz) < 1e-6, idxV = b;
        elseif abs(az - 0) < 1e-6, idxN = b;
        elseif abs(az - 90) < 1e-6, idxE = b;
        elseif abs(az - 180) < 1e-6, idxS = b;
        elseif abs(az - 270) < 1e-6, idxW = b;
        end
    end

    if isempty(idxV) || isempty(idxN) || isempty(idxE) || isempty(idxS) || isempty(idxW)
        error('Required DBS beams (V, N, E, S, W) were not found in the raw data.');
    end

    % =============================================================
    % DBS Wind Retrieval Equations
    % =============================================================
    theta = deg2rad(Header(idxN).m_fOffZenith);

    % Zonal (East-West)
    u = (V_radial(idxE, :) - V_radial(idxW, :)) ./ (2 * sin(theta));
    
    % Meridional (North-South)
    v = (V_radial(idxN, :) - V_radial(idxS, :)) ./ (2 * sin(theta));
    
    % Vertical
    w = V_radial(idxV, :);
    
    % Quality Control: Re-order V_radial so it always outputs [V, N, E, S, W] 
    % regardless of how they were ordered in the raw file
    V_radial = V_radial([idxV, idxN, idxE, idxS, idxW], :);
    spectra_all = spectra_all([idxV, idxN, idxE, idxS, idxW]);
end
