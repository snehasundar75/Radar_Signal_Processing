function [u, v, w, V_radial, spectra_all, vel_axis, altitudes] = alg_simple(Header)
% ALG_SIMPLE Standard peak-picking moment estimation without adaptive tracking.

    numBeams = length(Header);
    numRangeBins = Header(1).m_sNumOfRangeBins;
    V_radial = NaN(numBeams, numRangeBins);
    spectra_all = cell(numBeams, 1);

    [vel_axis, ~, ~, altitudes] = util_vel_axis(Header(1));
    nfft = Header(1).m_sNFFT;
    dc_idx = floor(nfft / 2) + 1;

    for b = 1:numBeams
        beam = Header(b);
        Praw = util_compute_spectra(beam.BeamData, nfft);

        % Preprocessing: Clutter removal and HS noise subtraction
        Pclean = Praw;
        for r = 1:numRangeBins
            Pclean(r, (dc_idx-1):(dc_idx+1)) = (Pclean(r, dc_idx-2) + Pclean(r, dc_idx+2)) / 2;
        end
        noise_level = util_hs_noise(Pclean, beam.m_sNumOfInCohIntegrations);
        for r = 1:numRangeBins
            Pclean(r, :) = max(Pclean(r, :) - noise_level(r), 0);
        end
        spectra_all{b} = Pclean;

        % Global peak picking at each range bin
        for r = 1:numRangeBins
            P = Pclean(r, :);
            [max_val, l] = max(P);
            if max_val <= 0
                V_radial(b, r) = NaN;
                continue;
            end

            minI = l;
            while minI > 1 && P(minI - 1) > 0, minI = minI - 1; end
            maxI = l;
            while maxI < nfft && P(maxI + 1) > 0, maxI = maxI + 1; end

            P_block = P(minI:maxI);
            V_block = vel_axis(minI:maxI);
            tot_pwr = sum(P_block);
            if tot_pwr > 0
                V_radial(b, r) = sum(P_block .* V_block) / tot_pwr;
            else
                V_radial(b, r) = vel_axis(l);
            end
        end
    end

    % DBS 3D Wind Retrieval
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

    theta = deg2rad(Header(idxN).m_fOffZenith);
    u = (V_radial(idxE, :) - V_radial(idxW, :)) ./ (2 * sin(theta));
    v = (V_radial(idxN, :) - V_radial(idxS, :)) ./ (2 * sin(theta));
    w = V_radial(idxV, :);
end
