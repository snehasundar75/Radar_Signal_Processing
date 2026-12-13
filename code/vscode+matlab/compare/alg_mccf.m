function [u, v, w, V_radial, spectra_all, vel_axis, altitudes] = alg_mccf(Header)
% ALG_MCCF Implementation of the Mutual Convolution Cost Function (MCCF) pipeline.
% Based on Tang et al.

    numBeams = length(Header);
    numRangeBins = Header(1).m_sNumOfRangeBins;
    V_radial = NaN(numBeams, numRangeBins);
    spectra_all = cell(numBeams, 1);

    [vel_axis, ~, ~, altitudes] = util_vel_axis(Header(1));
    nfft = Header(1).m_sNFFT;

    for b = 1:numBeams
        beam = Header(b);
        % Mutual convolution power spectrum
        P_mc = util_mc_spectra(beam.BeamData, nfft);
        spectra_all{b} = P_mc;

        % MCCF Moment Estimation using ST Window Cost Function
        prev_loc = round(nfft / 2);
        W_power = 0.8;
        W_jump  = 0.2;

        for r = 1:numRangeBins
            P = P_mc(r, :);
            % Find local peaks (safe fallback if Signal Processing Toolbox is absent)
            if exist('findpeaks', 'file') == 2 || exist('findpeaks', 'builtin') == 5
                [pks, locs] = findpeaks(P);
            else
                locs = find(P(2:end-1) > P(1:end-2) & P(2:end-1) > P(3:end)) + 1;
                pks = P(locs);
            end
            if isempty(pks)
                [~, l] = max(P);
                locs = l;
                pks = P(l);
            end

            best_cost = Inf;
            best_loc = locs(1);

            for p_idx = 1:length(locs)
                loc = locs(p_idx);
                pwr = pks(p_idx);
                pwr_penalty = 1 / (pwr + 1e-6);

                if r == 1
                    jump_penalty = 0;
                else
                    jump_penalty = abs(loc - prev_loc) / nfft;
                end

                cost = W_power * pwr_penalty + W_jump * jump_penalty;
                if cost < best_cost
                    best_cost = cost;
                    best_loc = loc;
                end
            end

            prev_loc = best_loc;

            % Determine zero-crossing boundaries around best_loc
            minI = best_loc;
            while minI > 1 && P(minI - 1) > 0, minI = minI - 1; end
            maxI = best_loc;
            while maxI < nfft && P(maxI + 1) > 0, maxI = maxI + 1; end

            P_block = P(minI:maxI);
            V_block = vel_axis(minI:maxI);
            tot_pwr = sum(P_block);
            if tot_pwr > 0
                V_radial(b, r) = sum(P_block .* V_block) / tot_pwr;
            else
                V_radial(b, r) = vel_axis(best_loc);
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
