function ime_plot_results(u, v, w, V_radial, spectra_all, vel_axis, altitudes, u_ref, v_ref, w_ref, ref_V_radial)
% IME_PLOT_RESULTS Generates professional plots for the complete IME output.

    beam_names = ["Vertical", "North", "East", "South", "West"];

    % Convert altitude to km if provided in meters
    if max(altitudes) > 100
        alt_km = altitudes / 1000;
    else
        alt_km = altitudes;
    end

    % -------------------------------------------------------------
    % Plot 1: 5-Beam Doppler Spectra Heatmaps
    % -------------------------------------------------------------
    figure('Position', [50, 50, 1800, 400], 'Name', 'IME 5-Beam Heatmaps');
    for i = 1:5
        subplot(1, 5, i);
        % 1. Spectral Smoothing along velocity axis
        S_smoothed = movmean(spectra_all{i}, 5, 2); 
        
        % 2. Global normalization (preserves true atmospheric power decay with altitude,
        % preventing high-altitude noise from being artificially amplified to 0 dB yellow)
        S_norm = S_smoothed / max(S_smoothed(:));
        S_db = 10 * log10(S_norm + 1e-12);
        
        % 3. Plot heatmap
        imagesc(vel_axis, alt_km, S_db);
        hold on;
        
        % 4. Fix axis: start from bottom (0,0) and go upwards!
        set(gca, 'YDir', 'normal');
        
        % 5. Use natural Parula colormap (same as MCCF, no forced clamping)
        colormap(gca, 'parula');
        
        % Plot the final extracted trace (Solid Black)
        plot(V_radial(i, :), alt_km, 'k-', 'LineWidth', 2);
        
        % Plot Legacy Reference M1 if it was passed in (Dashed Red)
        if exist('ref_V_radial', 'var') && any(ref_V_radial(i, :))
            plot(ref_V_radial(i, :), alt_km, 'r--', 'LineWidth', 1.5);
            legend('IME Trace', 'ref', 'Location', 'best');
        else
            legend('IME Trace', 'Location', 'best');
        end
        
        title(sprintf('%s Beam', beam_names(i)));
        xlabel('Doppler Velocity (m/s)');
        if i == 1, ylabel('Altitude (km)'); end
        
        xlim([-8 8]); % Standard atmospheric velocity range (same as MCCF)
        if i == 5, colorbar; end % Add colorbar on the last beam
    end
    sgtitle('IME Algorithm: Final Profile Traces over Preprocessed Spectra');

    % -------------------------------------------------------------
    % Plot 2: Final U, V, W Wind Velocities (With Reference Overlay)
    % -------------------------------------------------------------
    figure('Position', [100, 100, 1200, 600], 'Name', 'IME vs Reference Wind Vectors');
    
    % Zonal (U)
    subplot(1,3,1);
    plot(u, alt_km, 'b-', 'LineWidth', 2); hold on;
    if exist('u_ref', 'var') && ~isempty(u_ref), plot(u_ref, alt_km, 'r--', 'LineWidth', 1.5); legend('IME', 'reference'); end
    title('Zonal Velocity (U)'); xlabel('Velocity (m/s)'); ylabel('Altitude (km)');
    grid on;
    
    % Meridional (V)
    subplot(1,3,2);
    plot(v, alt_km, 'g-', 'LineWidth', 2); hold on;
    if exist('v_ref', 'var') && ~isempty(v_ref), plot(v_ref, alt_km, 'r--', 'LineWidth', 1.5); legend('IME', 'reference'); end
    title('Meridional Velocity (V)'); xlabel('Velocity (m/s)'); ylabel('Altitude (km)');
    grid on;
    
    % Vertical (W)
    subplot(1,3,3);
    plot(w, alt_km, 'k-', 'LineWidth', 2); hold on;
    if exist('w_ref', 'var') && ~isempty(w_ref), plot(w_ref, alt_km, 'r--', 'LineWidth', 1.5); legend('IME', 'reference'); end
    title('Vertical Velocity (W)'); xlabel('Velocity (m/s)'); ylabel('Altitude (km)');
    grid on;
    
    sgtitle('Wind Profile: Improved Moments Estimation vs  Reference');
end