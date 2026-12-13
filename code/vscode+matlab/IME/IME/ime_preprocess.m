function [Pclean, noise_level] = ime_preprocess(beam)
% IME_PREPROCESS (Step A)
% 1. Removes ground clutter (DC bin) by interpolation
% 2. Applies a 5-point moving average filter
% 3. Estimates and subtracts Hildebrand-Sekhon noise

    Praw = beam.spectra;
    [num_bins, nfft] = size(Praw);
    
    Pclean = zeros(num_bins, nfft);
    noise_level = zeros(num_bins, 1);
    
    % DC is at the center after fftshift
    dc_idx = floor(nfft / 2) + 1;
    
    for r = 1:num_bins
        spec_r = Praw(r, :);
        
        % 1. Ground Clutter Removal
        % Interpolate the DC bin and its immediate neighbors 
        % using the average of the points just outside the clutter
        left_val = spec_r(dc_idx - 2);
        right_val = spec_r(dc_idx + 2);
        avg_val = (left_val + right_val) / 2;
        spec_r((dc_idx-1):(dc_idx+1)) = avg_val;
        
        % 2. Smoothing (5-point moving average to filter transient interference)
        spec_r = movmean(spec_r, 5);
        
        % Store temporarily for noise estimation
        Pclean(r, :) = spec_r;
    end
    
    % 3. Noise Estimation using the function you provided (HS_noise_estimate)
    % We pass InCohIntegrations as 'M' for the variance calculations
    M = beam.m_sNumOfInCohIntegrations;
    noise_level = HS_noise_estimate(Pclean, M);
    
    % 4. Noise Subtraction
    for r = 1:num_bins
        Pclean(r, :) = Pclean(r, :) - noise_level(r);
    end
    
    % Clip any negative values that fell below the noise floor to zero
    Pclean(Pclean < 0) = 0;
end