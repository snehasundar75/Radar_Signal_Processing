function spectra = util_mc_spectra(beamData, nfft)
% UTIL_MC_SPECTRA Computes Mutual Convolution (MC) power spectra from raw IQ data.
% Based on Tang et al. (MCCF method).

    [rangeBins, orig_nfft, nInCoh] = size(beamData);
    if nargin < 2 || isempty(nfft), nfft = orig_nfft; end

    spectraCube = zeros(rangeBins, nfft, nInCoh);
    seg_len = 512;
    num_delays = 4;
    step = floor((orig_nfft - seg_len) / (num_delays - 1));

    for bin = 1:rangeBins
        for inCoh = 1:nInCoh
            signal = squeeze(beamData(bin, :, inCoh));

            % 1. Frequency domain DC clutter masking
            F_sig = fft(signal);
            noise_val = median(abs(F_sig));
            mask_bins = [1, 2, 3, orig_nfft, orig_nfft-1];
            F_sig(mask_bins) = noise_val * exp(1j * 2 * pi * rand(1, length(mask_bins)));
            signal_clean = ifft(F_sig);

            % 2. Mutual Convolution
            v_r1 = signal_clean(1:seg_len);
            conv_accum = zeros(1, 2*seg_len - 1);

            for d = 2:num_delays
                start_idx = 1 + (d-1)*step;
                v_ri = signal_clean(start_idx : start_idx+seg_len-1);
                v_ri_hr = conj(v_ri(end:-1:1)); % Hermitian reversal
                conv_accum = conv_accum + conv(v_r1, v_ri_hr);
            end
            conv_accum = conv_accum / (num_delays - 1);

            % 3. Pad or truncate to nfft
            final_len = length(conv_accum);
            if final_len < nfft
                padded_sig = zeros(1, nfft);
                offset = floor((nfft - final_len)/2);
                padded_sig(offset+1 : offset+final_len) = conv_accum;
            elseif final_len > nfft
                offset = floor((final_len - nfft)/2);
                padded_sig = conv_accum(offset+1 : offset+nfft);
            else
                padded_sig = conv_accum;
            end

            % 4. MCLMS smoothing filter
            smoothed_sig = smoothdata(padded_sig, 'gaussian', 5);

            % 5. Final Power Spectrum
            spec = abs(fftshift(fft(smoothed_sig))) .^ 2;
            spectraCube(bin, :, inCoh) = spec;
        end
    end

    spectra = mean(spectraCube, 3);
end
