function moments = ime_calculate_moments(P, vel_axis, noise_level)
% IME_CALCULATE_MOMENTS Calculates true Doppler spectral moments for a given peak.
%
% SCIENTIFIC IMPROVEMENTS:
% - Prevents integration of negative noise-subtracted power.
% - Strict boundary checking for the 2nd Moment (Variance/Spectral Width).

    % 1. Noise subtraction and bounding
    Ps = P - noise_level;
    Ps(Ps < 0) = 0;

    % 2. Find the peak
    [max_pow, peak_idx] = max(Ps);
    if max_pow <= 0
        moments.M0 = 0; moments.M1 = NaN; moments.M2 = NaN;
        moments.width = NaN; moments.SNR = -Inf;
        return;
    end

    % 3. Trace boundaries exactly to the zero-crossings
    left = peak_idx;
    while left > 1 && Ps(left-1) > 0
        left = left - 1;
    end

    right = peak_idx;
    while right < length(Ps) && Ps(right+1) > 0
        right = right + 1;
    end

    % 4. Extract the continuous signal segment
    idx = left:right;
    Pseg = Ps(idx);
    Vseg = vel_axis(idx);

    % 5. Zeroth Moment (Total Power)
    M0 = sum(Pseg);
    if M0 <= 0
        moments.M0 = 0; moments.M1 = NaN; moments.M2 = NaN;
        moments.width = NaN; moments.SNR = -Inf;
        return;
    end

    % 6. First Moment (Power-Weighted Mean Velocity)
    M1 = sum(Vseg .* Pseg) / M0;

    % 7. Second Central Moment (Variance & Spectral Width)
    M2 = sum(((Vseg - M1).^2) .* Pseg) / M0;
    width = sqrt(M2);

    % 8. Signal-to-Noise Ratio (dB)
    total_noise = noise_level * length(Ps); % Total noise across the whole NFFT
    SNR = 10 * log10(M0 / total_noise);

    % Assign Output
    moments.M0 = M0;
    moments.M1 = M1;
    moments.M2 = M2;
    moments.width = width;
    moments.SNR = SNR;
end