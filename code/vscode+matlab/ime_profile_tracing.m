function profile = ime_profile_tracing(candidates, theta, delta_R)
% ime_profile_tracing
%
% IME profile tracing using wind-shear continuity
% and normalized SNR cost.
%
% Input:
%   candidates : candidate peaks from ime_adaptive_windows
%   theta      : beam off-zenith angle [deg]
%   delta_R    : range resolution [m]
%
% Output:
%   profile : selected candidate at each range bin

    numRangeBins = length(candidates);

    % -------------------------------------------------------------
    % Create EMPTY profile with the SAME structure as candidates
    % -------------------------------------------------------------

    emptyCandidate = struct( ...
        'idx', NaN, ...
        'velocity', NaN, ...
        'power', NaN, ...
        'snr_db', NaN, ...
        'width', NaN);

    profile = repmat(emptyCandidate, numRangeBins, 1);

    % -------------------------------------------------------------
    % IME cost weights
    % -------------------------------------------------------------

    w1 = 0.4;
    w2 = 0.6;

    % -------------------------------------------------------------
    % Maximum velocity change
    % -------------------------------------------------------------

    delta_vm = 0.05 * sind(theta) * delta_R;

    if delta_vm <= 0
        delta_vm = 0.05 * delta_R;
    end

    % =============================================================
    % FIRST RANGE BIN
    % =============================================================

    first = candidates{1};

    if isempty(first)
        return;
    end

    % Select strongest candidate
    [~, j0] = max([first.power]);

    profile(1) = first(j0);

    previous_candidates = first;

    % =============================================================
    % TRACE THROUGH RANGE
    % =============================================================

    for r = 2:numRangeBins

        current = candidates{r};

        if isempty(current)
            continue;
        end

        prev = previous_candidates;

        % ---------------------------------------------------------
        % Normalize SNR
        % ---------------------------------------------------------

        current_snr = [current.snr_db];

        max_snr = max(current_snr);

        if max_snr > 0
            normalized_snr = current_snr ./ max_snr;
        else
            normalized_snr = zeros(size(current_snr));
        end

        numCurrent = length(current);
        numPrevious = length(prev);

        bestCost = -Inf;
        bestCurrent = [];

        % ---------------------------------------------------------
        % Compare current candidates with previous candidates
        % ---------------------------------------------------------

        for j = 1:numCurrent

            for k = 1:numPrevious

                dv = abs(current(j).velocity - ...
                         prev(k).velocity);

                % -------------------------------------------------
                % Wind continuity membership
                % -------------------------------------------------

                if dv <= delta_vm

                    T = 1;

                elseif dv < 2*delta_vm

                    T = (2*delta_vm - dv) / delta_vm;

                else

                    T = 0;

                end

                % -------------------------------------------------
                % IME cost
                % -------------------------------------------------

                C = w1*T + w2*normalized_snr(j);

                if C > bestCost

                    bestCost = C;
                    bestCurrent = j;

                end

            end

        end

        % ---------------------------------------------------------
        % Save selected candidate
        % ---------------------------------------------------------

        if ~isempty(bestCurrent)

            profile(r) = current(bestCurrent);

            previous_candidates = current;

        end

    end

end