function ime_plot_results(u, v, w, V_radial, spectra_all, vel_axis, altitudes, u_ref, v_ref, w_ref, ref_V_radial)
% IME_PLOT_RESULTS Generates professional plots for the complete IME output.

    beam_names = ["Vertical", "North", "East", "South", "West"];

    % -------------------------------------------------------------
    % Plot 1: 5-Beam Doppler Spectra Heatmaps
    % -------------------------------------------------------------
    figure('Position', [50, 50, 1800, 400], 'Name', 'IME 5-Beam Heatmaps');
    for i = 1:5
        subplot(1, 5, i);
        imagesc(vel_axis, altitudes, 10*log10(spectra_all{i} + 1e-10));
        hold on;
        
        % Plot the final extracted trace (Solid Black)
        plot(V_radial(i, :), altitudes, 'k-', 'LineWidth', 2);
        
        % Plot Legacy Reference M1 if it was passed in (Dashed Red)
        if exist('ref_V_radial', 'var') && any(ref_V_radial(i, :))
            plot(ref_V_radial(i, :), altitudes, 'r--', 'LineWidth', 1.5);
            legend('IME Trace', 'Legacy M1', 'Location', 'best');
        else
            legend('IME Trace', 'Location', 'best');
        end
        
        title(sprintf('%s Beam', beam_names(i)));
        xlabel('Doppler Velocity (m/s)');
        if i == 1, ylabel('Altitude (m)'); end
        
        xlim([-20 20]); % Standardize width
    end
    sgtitle('IME Algorithm: Final Profile Traces over Preprocessed Spectra');

    % -------------------------------------------------------------
    % Plot 2: Final U, V, W Wind Velocities (With Reference Overlay)
    % -------------------------------------------------------------
    figure('Position', [100, 100, 1200, 600], 'Name', 'IME vs Reference Wind Vectors');
    
    % Zonal (U)
    subplot(1,3,1);
    plot(u, altitudes, 'b-', 'LineWidth', 2); hold on;
    if exist('u_ref', 'var') && ~isempty(u_ref), plot(u_ref, altitudes, 'r--', 'LineWidth', 1.5); legend('IME', 'Legacy'); end
    title('Zonal Velocity (U)'); xlabel('Velocity (m/s)'); ylabel('Altitude (m)');
    grid on;
    
    % Meridional (V)
    subplot(1,3,2);
    plot(v, altitudes, 'g-', 'LineWidth', 2); hold on;
    if exist('v_ref', 'var') && ~isempty(v_ref), plot(v_ref, altitudes, 'r--', 'LineWidth', 1.5); legend('IME', 'Legacy'); end
    title('Meridional Velocity (V)'); xlabel('Velocity (m/s)');
    grid on;
    
    % Vertical (W)
    subplot(1,3,3);
    plot(w, altitudes, 'k-', 'LineWidth', 2); hold on;
    if exist('w_ref', 'var') && ~isempty(w_ref), plot(w_ref, altitudes, 'r--', 'LineWidth', 1.5); legend('IME', 'Legacy'); end
    title('Vertical Velocity (W)'); xlabel('Velocity (m/s)');
    grid on;
    
    sgtitle('3D Wind Profile: Improved Moments Estimation vs Legacy Reference');
end