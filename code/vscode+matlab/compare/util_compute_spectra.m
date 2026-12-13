function spectra = util_compute_spectra(beamData, nfft)
% UTIL_COMPUTE_SPECTRA Standard FFT Doppler power spectra computation.
%
% beamData : [RangeBins x NFFT x InCoh]
% spectra  : [RangeBins x NFFT] averaged power spectrum

    [numBins, nNFFT, numInCoh] = size(beamData);
    if nargin < 2 || isempty(nfft), nfft = nNFFT; end

    spectra = zeros(numBins, nfft);
    win = hanning(nfft);

    for r = 1:numBins
        for i = 1:numInCoh
            sig = squeeze(beamData(r, :, i));
            windowed = sig(:) .* win;
            S = fftshift(fft(windowed, nfft));
            spectra(r, :) = spectra(r, :) + (abs(S).^2)';
        end
    end
    spectra = spectra / numInCoh;
end
