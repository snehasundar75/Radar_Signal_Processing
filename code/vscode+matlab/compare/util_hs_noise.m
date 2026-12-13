function noise_level = util_hs_noise(spectra, M)
% UTIL_HS_NOISE Hildebrand-Sekhon objective noise floor estimation.
%
% Input:
%   spectra : [numRangeBins x NFFT] power spectrum matrix
%   M       : number of incoherent integrations
% Output:
%   noise_level : [numRangeBins x 1] estimated noise power per bin

    [numBins, N] = size(spectra);
    noise_level = zeros(numBins, 1);
    if nargin < 2 || M < 1, M = 1; end

    for r = 1:numBins
        A = sort(spectra(r, :), 'ascend');
        n = 1:N;
        Pn = cumsum(A) ./ n;
        secondMoment = cumsum(A.^2) ./ n;
        Qn = secondMoment - Pn.^2;
        Qn(Qn <= 0) = NaN;

        Rn = (Pn.^2) ./ (M .* Qn);
        valid = find(Rn > 1);

        if isempty(valid)
            k = max(1, round(0.1 * N));
        else
            k = max(valid);
        end
        noise_level(r) = Pn(k);
    end
end
