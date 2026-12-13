function beam = ime_compute_spectra(beam)
% ime_compute_spectra
% Converts decoded/coherently integrated complex IQ time series
% into an incoherently averaged Doppler power spectrum.
%
% Input:
%   beam.BeamData : [rangeBins x NFFT x incoherentIntegrations]
%
% Output:
%   beam.spectra : [rangeBins x NFFT] power spectrum
%
% Processing:
%   1. Hann window in slow time
%   2. FFT along pulse/coherent-integration dimension
%   3. Magnitude squared
%   4. Incoherent averaging
%   5. fftshift
%
% IMPORTANT:
%   No global normalization is performed here because the
%   Hildebrand-Sekhon noise estimator must operate on the
%   actual relative power scale.

    X = beam.BeamData;

    [numRangeBins, nfft, numIncoh] = size(X);

    % -------------------------------------------------------------
    % 1. Hann window in slow-time / pulse dimension
    % -------------------------------------------------------------

    w = hann(nfft, 'periodic');

    % Reshape for implicit expansion:
    % [1 x NFFT x 1]
    w = reshape(w, 1, nfft, 1);

    Xw = X .* w;

    % -------------------------------------------------------------
    % 2. FFT along slow-time dimension
    % -------------------------------------------------------------

    Xf = fft(Xw, [], 2);

    % -------------------------------------------------------------
    % 3. Power spectrum
    % -------------------------------------------------------------

    P = abs(Xf).^2;

    % -------------------------------------------------------------
    % 4. Incoherent integration
    %
    % Average power, NOT complex FFT values.
    % -------------------------------------------------------------

    Pavg = mean(P, 3);

    % -------------------------------------------------------------
    % 5. Put zero Doppler at center
    % -------------------------------------------------------------

    Pavg = fftshift(Pavg, 2);

    % -------------------------------------------------------------
    % Store
    % -------------------------------------------------------------

    beam.spectra = real(Pavg);

end