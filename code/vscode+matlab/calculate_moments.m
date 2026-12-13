function moments = calculate_moments(P, vel_axis, noise_level)
% calculate_moments
%
% Calculates Doppler spectral moments.
%
% Input:
%   P            : Doppler power spectrum
%   vel_axis     : velocity axis [m/s]
%   noise_level  : noise power
%
% Output:
%   moments.M0   : zeroth moment / total signal power
%   moments.M1   : mean Doppler velocity [m/s]
%   moments.M2   : variance [m^2/s^2]
%   moments.width: RMS Doppler width [m/s]
%   moments.SNR  : SNR [dB]

    % -------------------------------------------------------------
    % Noise subtraction
    % -------------------------------------------------------------

    Ps = P - noise_level;

    Ps(Ps < 0) = 0;

    % -------------------------------------------------------------
    % Peak
    % -------------------------------------------------------------

    [~, peak] = max(Ps);

    if Ps(peak) <= 0

        moments.M0 = 0;
        moments.M1 = NaN;
        moments.M2 = NaN;
        moments.width = NaN;
        moments.SNR = -Inf;

        return;
    end

    % -------------------------------------------------------------
    % Determine spectral limits
    %
    % Start from peak and move until signal reaches zero.
    % -------------------------------------------------------------

    left = peak;

    while left > 1 && Ps(left-1) > 0
        left = left - 1;
    end

    right = peak;

    while right < length(Ps) && Ps(right+1) > 0
        right = right + 1;
    end

    idx = left:right;

    Pseg = Ps(idx);
    Vseg = vel_axis(idx);

    % -------------------------------------------------------------
    % Zeroth moment
    % -------------------------------------------------------------

    M0 = sum(Pseg);

    if M0 <= 0

        moments.M0 = 0;
        moments.M1 = NaN;
        moments.M2 = NaN;
        moments.width = NaN;
        moments.SNR = -Inf;

        return;
    end

    % -------------------------------------------------------------
    % First moment
    % -------------------------------------------------------------

    M1 = sum(Vseg .* Pseg) / M0;

    % -------------------------------------------------------------
    % Second central moment
    % -------------------------------------------------------------

    M2 = sum(((Vseg - M1).^2) .* Pseg) / M0;

    % RMS spectral width
    width = sqrt(M2);

    % -------------------------------------------------------------
    % SNR
    % -------------------------------------------------------------

    SNR = 10*log10(M0 / ...
                   (noise_level * length(Pseg)));

    % -------------------------------------------------------------
    % Output
    % -------------------------------------------------------------

    moments.M0 = M0;
    moments.M1 = M1;
    moments.M2 = M2;
    moments.width = width;
    moments.SNR = SNR;

end