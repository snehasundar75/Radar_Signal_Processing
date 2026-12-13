function [spectra_clean, noise_level] = ime_preprocess(beam)
% ime_preprocess
%
% IME preprocessing based on Li et al.:
%   1. Ground clutter/DC interpolation
%   2. Five-point moving average
%   3. Hildebrand-Sekhon noise estimation
%   4. Noise subtraction
%   5. Negative values set to zero
%
% Input:
%   beam.spectra : [rangeBins x NFFT]
%
% Output:
%   spectra_clean : noise-subtracted Doppler spectra
%   noise_level   : noise power for each range bin

    spectra = beam.spectra;

    [numRangeBins, nfft] = size(spectra);

    % DC is at center after fftshift.
    center_idx = floor(nfft/2) + 1;

    % =============================================================
    % 1. Ground clutter / DC removal
    % =============================================================

    % IME paper:
    % interpolate the three spectral points around zero frequency
    % using neighboring spectral values.

    for r = 1:numRangeBins

        left_val  = spectra(r, center_idx - 2);
        right_val = spectra(r, center_idx + 2);

        replacement = 0.5 * (left_val + right_val);

        spectra(r, center_idx-1:center_idx+1) = replacement;
    end

    % =============================================================
    % 2. Five-point moving average
    % =============================================================

    spectra = movmean(spectra, 5, 2);

    % =============================================================
    % 3. Hildebrand-Sekhon noise estimation
    % =============================================================

    % Important:
    % estimate noise from the spectrum before subtracting noise.
    noise_level = HS_noise_estimate(spectra, ...
                                    beam.m_sNumOfInCohIntegrations);

    % =============================================================
    % 4. Noise subtraction
    % =============================================================

    spectra_clean = spectra - noise_level;

    % =============================================================
    % 5. Negative values become zero
    % =============================================================

    spectra_clean(spectra_clean < 0) = 0;

end