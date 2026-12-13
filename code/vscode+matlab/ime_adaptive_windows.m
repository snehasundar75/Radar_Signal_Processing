function candidates = ime_adaptive_windows(spectra, noise_level, vel_axis)
% ime_adaptive_windows
%
% Adaptive Doppler-window and prospective peak selection.
%
% Input:
%   spectra     : [rangeBins x NFFT] noise-subtracted spectra
%   noise_level : noise floor for each range bin
%   vel_axis    : Doppler velocity axis [1 x NFFT]
%
% Output:
%   candidates{r} : candidate peaks for range bin r
%
% Maximum:
%   3 candidates per range bin.

    [numRangeBins, nfft] = size(spectra);

    candidates = cell(numRangeBins, 1);

    % -------------------------------------------------------------
    % IME parameter
    % -------------------------------------------------------------

    total_bandwidth = max(vel_axis) - min(vel_axis);

    % Paper: Doppler window < 20% of total Doppler axis
    window_width = 0.20 * total_bandwidth;

    half_width = window_width / 2;

    previous_velocity = NaN;

    % =============================================================
    % Range-bin loop
    % =============================================================

    for r = 1:numRangeBins

        P = spectra(r, :);
        Sn = noise_level(r);

        % ---------------------------------------------------------
        % First range bin
        % ---------------------------------------------------------

        if r == 1

            [~, peak_idx] = max(P);

            center_velocity = vel_axis(peak_idx);

        else

            center_velocity = previous_velocity;

        end

        % ---------------------------------------------------------
        % Adaptive Doppler window
        % ---------------------------------------------------------

        lower_velocity = center_velocity - half_width;
        upper_velocity = center_velocity + half_width;

        idx_window = find( ...
            vel_axis >= lower_velocity & ...
            vel_axis <= upper_velocity);

        if isempty(idx_window)
            candidates{r} = struct([]);
            continue;
        end

        % ---------------------------------------------------------
        % Search only inside window
        % ---------------------------------------------------------

        Pwin = P(idx_window);

        % ---------------------------------------------------------
        % Iteratively select up to 3 peaks
        % ---------------------------------------------------------

        selected = struct( ...
            'idx', {}, ...
            'velocity', {}, ...
            'power', {}, ...
            'snr_db', {}, ...
            'width', {});

        Pworking = Pwin;

        for p = 1:3

            if isempty(Pworking)
                break;
            end

            [peak_power, local_idx] = max(Pworking);

            if peak_power <= 0
                break;
            end

            global_idx = idx_window(local_idx);

            % -----------------------------------------------------
            % SNR
            % -----------------------------------------------------

            if Sn > 0
                snr_linear = peak_power / Sn;
            else
                snr_linear = Inf;
            end

            snr_db = 10 * log10(snr_linear);

            % Paper requires SNR > 0 dB
            if snr_db <= 0
                break;
            end

            % -----------------------------------------------------
            % Determine peak boundaries
            % -----------------------------------------------------

            left = local_idx;
            right = local_idx;

            while left > 1 && Pworking(left-1) > 0
                left = left - 1;
            end

            while right < length(Pworking) && Pworking(right+1) > 0
                right = right + 1;
            end

            width = right - left + 1;

            % -----------------------------------------------------
            % Store candidate
            % -----------------------------------------------------

            newCandidate.idx      = global_idx;
            newCandidate.velocity = vel_axis(global_idx);
            newCandidate.power    = peak_power;
            newCandidate.snr_db   = snr_db;
            newCandidate.width    = width;

            selected(end+1) = newCandidate; %#ok<AGROW>

            % -----------------------------------------------------
            % Remove this peak from further consideration
            % -----------------------------------------------------

            Pworking(left:right) = 0;

        end

        candidates{r} = selected;

        % ---------------------------------------------------------
        % Determine center for next range bin
        %
        % Select candidate closest to current center.
        % ---------------------------------------------------------

        if ~isempty(selected)

            velocities = [selected.velocity];

            [~, closest] = min(abs(velocities - center_velocity));

            previous_velocity = velocities(closest);

        else

            % No valid candidate.
            % Keep previous center rather than inventing a velocity.

            if r == 1
                previous_velocity = center_velocity;
            end

        end

    end

end