function util_draw_boxplot(data_matrix, labels, y_label_str, title_str, is_log_scale)
% UTIL_DRAW_BOXPLOT Draws a professional boxplot matching report standards.
% Supports both linear and logarithmic Y-scale.
% Automatically uses MATLAB's native boxplot if Statistics Toolbox is installed,
% or seamlessly falls back to a clean native vector boxplot if not.

    if nargin < 3 || isempty(y_label_str)
        y_label_str = 'Value';
    end
    if nargin < 4 || isempty(title_str)
        title_str = 'Boxplot Distribution';
    end
    if nargin < 5 || isempty(is_log_scale)
        is_log_scale = false;
    end

    num_groups = size(data_matrix, 2);

    % Check if Statistics Toolbox boxplot is available
    has_stat_boxplot = (exist('boxplot', 'file') == 2);

    if has_stat_boxplot
        try
            boxplot(data_matrix, 'Labels', labels, 'Colors', [0.0 0.45 0.74], 'Symbol', 'r+');
            h_lines = findobj(gca, 'Type', 'Line');
            % Make median lines orange/red and prominent
            for h = 1:length(h_lines)
                if strcmp(get(h_lines(h), 'Tag'), 'Median')
                    set(h_lines(h), 'Color', [0.85 0.33 0.1], 'LineWidth', 2.0);
                end
            end
        catch
            has_stat_boxplot = false;
        end
    end

    if ~has_stat_boxplot
        % Native vector boxplot renderer (Zero Toolbox Dependency)
        hold on;
        box_width = 0.45;
        
        for j = 1:num_groups
            y = data_matrix(:, j);
            y = y(~isnan(y));
            if is_log_scale
                y = y(y > 0);
            end
            if isempty(y), continue; end
            
            y_sorted = sort(y);
            n = length(y_sorted);
            
            % Percentiles
            q1 = get_pct(y_sorted, 25);
            q2 = get_pct(y_sorted, 50); % median
            q3 = get_pct(y_sorted, 75);
            iqr_val = q3 - q1;
            
            w_low = max(y_sorted(1), q1 - 1.5 * iqr_val);
            w_high = min(y_sorted(end), q3 + 1.5 * iqr_val);
            if is_log_scale && w_low <= 0
                w_low = min(y_sorted(y_sorted > 0));
            end
            
            % Outliers
            outliers = y(y < w_low | y > w_high);
            
            % Draw Box (25th to 75th percentile)
            x_left  = j - box_width / 2;
            x_right = j + box_width / 2;
            patch([x_left, x_right, x_right, x_left], [q1, q1, q3, q3], ...
                [0.92, 0.96, 1.0], 'EdgeColor', [0.0, 0.45, 0.74], 'LineWidth', 1.5);
            
            % Draw Median line
            line([x_left, x_right], [q2, q2], 'Color', [0.85, 0.33, 0.1], 'LineWidth', 2.2);
            
            % Draw Whiskers (dashed)
            line([j, j], [q3, w_high], 'Color', [0.2, 0.2, 0.2], 'LineStyle', '--', 'LineWidth', 1.2);
            line([j, j], [q1, w_low],  'Color', [0.2, 0.2, 0.2], 'LineStyle', '--', 'LineWidth', 1.2);
            
            % Draw Whisker Caps
            cap_w = box_width * 0.4;
            line([j - cap_w/2, j + cap_w/2], [w_high, w_high], 'Color', [0.2, 0.2, 0.2], 'LineWidth', 1.2);
            line([j - cap_w/2, j + cap_w/2], [w_low,  w_low],  'Color', [0.2, 0.2, 0.2], 'LineWidth', 1.2);
            
            % Draw Outliers as '+'
            if ~isempty(outliers)
                plot(repmat(j, size(outliers)), outliers, '+', ...
                    'Color', [0.85, 0.33, 0.1], 'MarkerSize', 7, 'LineWidth', 1.3);
            end
        end
        
        xlim([0.5, num_groups + 0.5]);
        set(gca, 'XTick', 1:num_groups, 'XTickLabel', labels);
    end

    if is_log_scale
        set(gca, 'YScale', 'log');
    end

    xlabel('Method', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel(y_label_str, 'FontSize', 11, 'FontWeight', 'bold');
    title(title_str, 'FontSize', 12, 'FontWeight', 'bold');
    grid on;
end

function p = get_pct(y_sorted, pct)
    n = length(y_sorted);
    if n == 1, p = y_sorted(1); return; end
    idx = 1 + (n - 1) * (pct / 100);
    i_low = floor(idx);
    i_high = ceil(idx);
    weight = idx - i_low;
    p = (1 - weight) * y_sorted(i_low) + weight * y_sorted(i_high);
end
