function r = compute_safe_corr(x, y)
% COMPUTE_SAFE_CORR Computes Pearson correlation coefficient safely without Statistics Toolbox.
% Handles NaNs, zero variance, and short vectors gracefully.

    valid = ~isnan(x) & ~isnan(y);
    if sum(valid) < 3
        r = NaN;
        return;
    end

    x_val = x(valid);
    y_val = y(valid);

    std_x = std(x_val);
    std_y = std(y_val);

    if std_x == 0 || std_y == 0
        r = NaN;
    else
        C = corrcoef(x_val, y_val);
        r = C(1, 2);
    end
end
