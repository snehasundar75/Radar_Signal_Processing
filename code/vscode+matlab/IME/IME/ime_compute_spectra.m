function beam = ime_compute_spectra(beam)
% IME_COMPUTE_SPECTRA 
% Takes raw complex IQ data and generates the averaged Doppler power spectrum.

    % The dimensions are [RangeBins, NFFT, InCohIntegrations]
    raw_iq = beam.BeamData;
    [num_bins, nfft, num_incoh] = size(raw_iq);
    
    % Initialize spectra matrix
    spectra_raw = zeros(num_bins, nfft);
    
    % Hanning window to reduce spectral leakage
    win = hanning(nfft);
    
    for r = 1:num_bins
        for i = 1:num_incoh
            % Extract the IQ timeseries for this range bin and integration
            iq = squeeze(raw_iq(r, :, i));
            
            % Apply window, perform FFT, and shift zero-frequency (DC) to center
            windowed_iq = iq(:) .* win;
            S = fftshift(fft(windowed_iq));
            
            % Accumulate the power (magnitude squared)
            power_S = abs(S).^2;
            spectra_raw(r, :) = spectra_raw(r, :) + power_S';
        end
    end
    
    % Divide by the number of integrations to get the average
    beam.spectra = spectra_raw / num_incoh;
end