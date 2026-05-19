function motor_compare(Zdata, model, titleStr, I_raw)

    [Ysim, Fit] = compare(Zdata, model);
    t      = Zdata.SamplingInstants;
    y_meas = Zdata.OutputData;      % filtered
    y_sim  = Ysim.OutputData;

    rmse_w = rms(y_meas(:,1) - y_sim(:,1));
    rmse_i = rms(y_meas(:,2) - y_sim(:,2)) * 1000;

    if isstruct(Fit)
        fit_w = Fit.FitPercent(1);
        fit_i = Fit.FitPercent(2);
    else
        fit_w = Fit(1);
        fit_i = Fit(2);
    end

    figure('Name', sprintf('%s — Speed', titleStr));
    plot(t, y_meas(:,1), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8, 'DisplayName', 'Measured');
    hold on;
    plot(t, y_sim(:,1),  'r', 'LineWidth', 2.0, 'DisplayName', sprintf('Greyest  Fit = %.2f%%', fit_w));
    xlabel('Time (s)'); ylabel('\omega (rad/s)');
    title(sprintf('%s — Speed  |  Fit = %.2f%%  |  RMSE = %.4f rad/s', titleStr, fit_w, rmse_w));
    legend('Location', 'best'); grid on;

    figure('Name', sprintf('%s — Current', titleStr));
    plot(t, I_raw,        'Color', [0.6 0.6 0.6], 'LineWidth', 0.8, 'DisplayName', 'Raw');
    hold on;
    plot(t, y_meas(:,2),  'Color', [0.85 0.45 0.0], 'LineWidth', 1.2, 'DisplayName', 'Filtered');
    plot(t, y_sim(:,2),   'k',                       'LineWidth', 2.0, 'DisplayName', sprintf('Greyest  RMSE = %.1f mA', rmse_i));
    xlabel('Time (s)'); ylabel('I (A)');
    title(sprintf('%s — Current  |  Fit = %.2f%%  |  RMSE = %.1f mA', titleStr, fit_i, rmse_i));
    legend('Location', 'best'); grid on;

end