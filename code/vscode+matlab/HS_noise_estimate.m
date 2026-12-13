function noise_level = HS_noise_estimate(spectra, M)
% HS_noise_estimate
%
% Hildebrand-Sekhon noise estimation.
%
% Input:
%   spectra : [rangeBins x NFFT] power spectra
%   M       : number of incoherently averaged spectra
%
% Output:
%   noise_level : [rangeBins x 1]
%
% Method:
%   1. Sort spectrum in ascending order.
%   2. Calculate cumulative mean Pn.
%   3. Calculate cumulative variance Qn.
%   4. Evaluate:
%
%          Rn = Pn^2 / (M * Qn)
%
%   5. Noise consists of the largest subset of low-power
%      spectral samples satisfying Rn > 1.

    [numRangeBins, N] = size(spectra);

    noise_level = zeros(numRangeBins, 1);

    if M < 1
        M = 1;
    end

    for r = 1:numRangeBins

        % ---------------------------------------------------------
        % Step 1: Sort spectral power in ascending order
        % ---------------------------------------------------------

        A = sort(spectra(r, :), 'ascend');

        % ---------------------------------------------------------
        % Step 2: Running mean
        % ---------------------------------------------------------

        n = (1:N);

        Pn = cumsum(A) ./ n;

        % ---------------------------------------------------------
        % Running second moment
        % ---------------------------------------------------------

        secondMoment = cumsum(A.^2) ./ n;

        % Population variance estimate used in the radar formulation

        Qn = secondMoment - Pn.^2;

        % Numerical protection
        Qn(Qn <= 0) = NaN;

        % ---------------------------------------------------------
        % Step 3: Hildebrand-Sekhon criterion
        % ---------------------------------------------------------

        Rn = (Pn.^2) ./ (M .* Qn);

        % ---------------------------------------------------------
        % Find the largest low-power subset satisfying Rn > 1
        % ---------------------------------------------------------

        valid = find(Rn > 1);

        if isempty(valid)

            % No statistically valid noise region.
            % Conservative fallback: lowest few spectral points.

            k = max(1, round(0.1*N));

        else

            k = max(valid);

        end

        noise_level(r) = Pn(k);

    end

end