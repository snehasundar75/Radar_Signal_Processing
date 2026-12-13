function [u, v, w, V_radial, spectra_all, vel_axis, altitudes] = alg_ime(Header)
% ALG_IME Standalone implementation of the Improved Moments Estimation (IME) pipeline.
%
% Steps:
%   Step A: DC clutter removal, 5-pt moving average, Hildebrand-Sekhon noise subtraction.
%   Step B: Adaptive Doppler window (20% bandwidth), candidate peak selection, SNR test.
%   Step C: Dynamic programming profile tracing with wind shear constraint.

    numBeams = length(Header);
    numRangeBins = Header(1).m_sNumOfRangeBins;
    V_radial = NaN(numBeams, numRangeBins);
    spectra_all = cell(numBeams, 1);

    [vel_axis, ~, delta_R, altitudes] = util_vel_axis(Header(1));
    total_bandwidth = max(vel_axis) - min(vel_axis);
    half_width = (0.20 * total_bandwidth) / 2;

    for b = 1:numBeams
        beam = Header(b);
        Praw = util_compute_spectra(beam.BeamData, beam.m_sNFFT);
        [nBins, nfft] = size(Praw);
        dc_idx = floor(nfft / 2) + 1;

        % Step A: Preprocessing
        Pclean = zeros(nBins, nfft);
        for r = 1:nBins
            spec_r = Praw(r, :);
            % DC clutter interpolation
            spec_r((dc_idx-1):(dc_idx+1)) = (spec_r(dc_idx-2) + spec_r(dc_idx+2)) / 2;
            % 5-point moving average
            spec_r = movmean(spec_r, 5);
            Pclean(r, :) = spec_r;
        end

        noise_level = util_hs_noise(Pclean, beam.m_sNumOfInCohIntegrations);
        for r = 1:nBins
            Pclean(r, :) = max(Pclean(r, :) - noise_level(r), 0);
        end
        spectra_all{b} = Pclean;

        % Step B: Adaptive Window & Prospective Peaks
        candidates = cell(nBins, 1);
        prev_velocity = NaN;

        for r = 1:nBins
            P = Pclean(r, :);
            Sn = noise_level(r);

            if r == 1
                [~, peak_idx] = max(P);
                center_velocity = vel_axis(peak_idx);
            else
                center_velocity = prev_velocity;
            end

            lower_v = center_velocity - half_width;
            upper_v = center_velocity + half_width;
            idx_win = find(vel_axis >= lower_v & vel_axis <= upper_v);

            if isempty(idx_win)
                candidates{r} = struct([]);
                continue;
            end

            Pworking = P(idx_win);
            selected = struct('idx', {}, 'velocity', {}, 'power', {}, 'snr_db', {});

            for p = 1:3
                if isempty(Pworking), break; end
                [max_amp, loc] = max(Pworking);
                if max_amp <= 0, break; end

                left = loc;
                while left > 1 && Pworking(left-1) > 0, left = left - 1; end
                right = loc;
                while right < length(Pworking) && Pworking(right+1) > 0, right = right + 1; end

                P_peak = Pworking(left:right);
                V_peak = vel_axis(idx_win(left:right));
                tot_pwr = sum(P_peak);
                mean_v = sum(P_peak .* V_peak) / tot_pwr;

                if Sn > 0
                    snr_linear = tot_pwr / (Sn * nfft);
                else
                    snr_linear = Inf;
                end
                snr_db = 10 * log10(snr_linear);

                if snr_db <= 0, break; end

                newCand.idx = idx_win(loc);
                newCand.velocity = mean_v;
                newCand.power = tot_pwr;
                newCand.snr_db = snr_db;
                selected(end+1) = newCand;

                Pworking(left:right) = 0;
            end

            candidates{r} = selected;
            if ~isempty(selected)
                prev_velocity = selected(1).velocity;
            end
        end

        % Step C: Profile Tracing (Dynamic Programming with Inter-Group Continuity)
        theta_rad = deg2rad(abs(beam.m_fOffZenith));
        delta_vm = 0.05 * sin(theta_rad) * delta_R;
        if delta_vm < 1.0, delta_vm = 1.0; end % Adaptive floor for tropical atmospheric wind shears

        group_size = 5;
        numGroups = ceil(nBins / group_size);
        prev_group_vel = NaN;

        for g = 1:numGroups
            start_bin = (g - 1) * group_size + 1;
            end_bin = min(g * group_size, nBins);
            bins_in_group = end_bin - start_bin + 1;

            cost_dp = cell(bins_in_group, 1);
            path_dp = cell(bins_in_group, 1);

            peaks_first = candidates{start_bin};
            if isempty(peaks_first)
                peaks_first = struct('velocity', NaN, 'power', NaN, 'snr_db', NaN);
                candidates{start_bin} = peaks_first;
            end
            num_peaks = length(peaks_first);
            cost_dp{1} = zeros(num_peaks, 1);
            path_dp{1} = num2cell(1:num_peaks)';

            snr_first = [peaks_first.snr_db];
            max_snr_1 = max(snr_first);
            if isempty(max_snr_1) || max_snr_1 <= 0, max_snr_1 = 1; end

            for p = 1:num_peaks
                v_p = peaks_first(p).velocity;
                P_rj = peaks_first(p).snr_db / max_snr_1;
                if isnan(P_rj) || P_rj < 0, P_rj = 0; end

                if g > 1 && ~isnan(prev_group_vel) && ~isnan(v_p)
                    x = abs(v_p - prev_group_vel);
                    if x <= delta_vm
                        T_x = 1.0;
                    elseif x < 2 * delta_vm
                        T_x = (2 * delta_vm - x) / delta_vm;
                    else
                        T_x = 0.0;
                    end
                    cost_dp{1}(p) = 0.4 * T_x + 0.6 * P_rj;
                else
                    cost_dp{1}(p) = 0.6 * P_rj;
                end
            end

            for step = 2:bins_in_group
                curr_bin = start_bin + step - 1;
                curr_peaks = candidates{curr_bin};
                prev_peaks = candidates{curr_bin - 1};

                if isempty(curr_peaks)
                    curr_peaks = struct('velocity', NaN, 'power', NaN, 'snr_db', NaN);
                    candidates{curr_bin} = curr_peaks;
                end

                n_curr = length(curr_peaks);
                n_prev = length(prev_peaks);
                cost_dp{step} = -Inf(n_curr, 1);
                path_dp{step} = cell(n_curr, 1);

                snr_vals = [curr_peaks.snr_db];
                max_snr = max(snr_vals);
                if isempty(max_snr) || max_snr <= 0, max_snr = 1; end

                for j = 1:n_curr
                    v_curr = curr_peaks(j).velocity;
                    P_rj = curr_peaks(j).snr_db / max_snr;
                    if isnan(P_rj) || P_rj < 0, P_rj = 0; end

                    best_c = -Inf;
                    best_prev_idx = 1;

                    for i_p = 1:n_prev
                        v_prev = prev_peaks(i_p).velocity;
                        if isnan(v_curr) || isnan(v_prev)
                            T_x = 0.5;
                        else
                            x = abs(v_curr - v_prev);
                            if x <= delta_vm
                                T_x = 1.0;
                            elseif x < 2 * delta_vm
                                T_x = (2 * delta_vm - x) / delta_vm;
                            else
                                T_x = 0.0;
                            end
                        end

                        link_cost = 0.4 * T_x + 0.6 * P_rj;
                        total_cost = cost_dp{step - 1}(i_p) + link_cost;

                        if total_cost > best_c
                            best_c = total_cost;
                            best_prev_idx = i_p;
                        end
                    end
                    cost_dp{step}(j) = best_c;
                    path_dp{step}{j} = [path_dp{step - 1}{best_prev_idx}, j];
                end
            end

            [~, winning_idx] = max(cost_dp{bins_in_group});
            winning_path = path_dp{bins_in_group}{winning_idx};

            for step = 1:bins_in_group
                r_idx = start_bin + step - 1;
                c_idx = winning_path(step);
                V_radial(b, r_idx) = candidates{r_idx}(c_idx).velocity;
            end
            
            % Update previous group velocity anchor for continuous inter-group tracing
            prev_group_vel = V_radial(b, end_bin);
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
