clc; clear; close all;

%% load data

filename = 'EXP_172.bin';
[~, exp_name, ~] = fileparts(filename);

fid = fopen(filename, 'rb');
if fid == -1, error('Cannot open file'); end

MAGIC = hex2dec('ABCD1234');

U_all = []; Va_all = []; Vb_all = [];
I_all = []; ticks_all = [];
block = 0;

while ~feof(fid)
    magic   = fread(fid, 1, 'uint32');  if isempty(magic), break; end
    version = fread(fid, 1, 'uint32');
    count   = fread(fid, 1, 'uint32');

    if magic ~= MAGIC
        warning('bad magic at block %d', block); break;
    end
    block = block + 1;

    u       = fread(fid, count, 'float32');
    Va      = fread(fid, count, 'float32');
    Vb      = fread(fid, count, 'float32');
    current = fread(fid, count, 'float32');
    ticks   = fread(fid, count, 'int32');

    U_all     = [U_all;     u];
    Va_all    = [Va_all;    Va];
    Vb_all    = [Vb_all;    Vb];
    I_all     = [I_all;     current];
    ticks_all = [ticks_all; ticks];
end

% flip sign if needed
if false, ticks_all = -ticks_all; end

fclose(fid);
fprintf('samples: %d\n', length(U_all));

%% time axis + derived signals

Ts = 50e-6;
Fs = 1/Ts;
t  = (0:length(U_all)-1)' * Ts;

Vmotor = Vb_all - Va_all;

%% quick raw plots

figure; plot(t, U_all);
title('Input u'); xlabel('t (s)'); ylabel('u (V)'); grid on;

figure; plot(t, Vmotor);
title('Motor Voltage Vb-Va'); xlabel('t (s)'); ylabel('V'); grid on;
exportgraphics(gcf, [exp_name '_voltage.png'], 'Resolution', 300);

figure; plot(t, I_all, 'b', 'LineWidth', 0.1);
title('Current'); xlabel('t (s)'); ylabel('I (A)'); grid on;

figure; plot(t, ticks_all);
title('Encoder ticks'); xlabel('t (s)'); ylabel('counts'); grid on;

% speed — differentiate ticks, filter hard at 5 Hz
PPR    = 64;
N_gear = 13.7335;
[bw, aw] = butter(2, 5/(Fs/2), 'low');
omega_raw = [0; diff(ticks_all)] / Ts / PPR * (2*pi);
omega     = filtfilt(bw, aw, omega_raw) / N_gear;

figure; plot(t, omega);
title('\omega filtered (5 Hz)'); xlabel('t (s)'); ylabel('rad/s'); grid on;

%% step detection config

T_skip     = 1.0;   % [s] ignore transient at start of each step
T_ss       = 3.0;   % [s] how much steady-state to keep
U_thresh   = 0.8;   % [V] minimum jump to call it a transition
MIN_STEP_T = 2.0;   % [s] debounce

%% find step boundaries

U_med = medfilt1(U_all, round(0.05*Fs));   % 50 ms median — kills spikes
dU    = abs(diff(U_med));
trans_raw = find(dU > U_thresh);

min_gap         = round(MIN_STEP_T * Fs);
step_starts_idx = 1;
last_trans      = -min_gap;

for k = 1:length(trans_raw)
    if (trans_raw(k) - last_trans) > min_gap
        step_starts_idx(end+1) = trans_raw(k) + 1; %#ok<AGROW>
        last_trans = trans_raw(k);
    end
end

step_ends_idx = [step_starts_idx(2:end)-1, length(U_all)];
N_steps       = length(step_starts_idx);
fprintf('steps detected: %d\n', N_steps);

%% extract steady-state windows

N_skip = round(T_skip * Fs);
N_ss   = round(T_ss   * Fs);

% pre-filter V and I at 1200 Hz
[bV, aV] = butter(2, 1200/(Fs/2), 'low');
[bI, aI] = butter(2, 1200/(Fs/2), 'low');
V_filt = filtfilt(bV, aV, Vmotor);
I_filt = filtfilt(bI, aI, I_all);

steps = struct();

for k = 1:N_steps
    i0    = step_starts_idx(k);
    i1    = step_ends_idx(k);
    i_ss0 = i0 + N_skip;
    i_ss1 = min(i_ss0 + N_ss - 1, i1);

    if i_ss0 >= i1
        warning('step %d too short — skipping', k);
        steps(k).valid = false;
        continue;
    end
    steps(k).valid = true;

    ss = i_ss0:i_ss1;

    steps(k).step_num   = k;
    steps(k).U_cmd      = mean(U_all(i0:i1));
    steps(k).t_start    = t(i0);
    steps(k).t_end      = t(i1);
    steps(k).t_ss_start = t(i_ss0);
    steps(k).t_ss_end   = t(i_ss1);

    steps(k).t_ss     = t(ss);
    steps(k).V_ss     = V_filt(ss);
    steps(k).I_ss     = I_filt(ss);
    steps(k).I_ss_raw = I_all(ss);
    steps(k).omega_ss = omega(ss);
    steps(k).ticks_ss = ticks_all(ss);

    steps(k).V_mean     = mean(steps(k).V_ss);
    steps(k).V_std      = std(steps(k).V_ss);
    steps(k).I_mean     = mean(steps(k).I_ss);
    steps(k).I_std      = std(steps(k).I_ss);
    steps(k).omega_mean = mean(steps(k).omega_ss);
    steps(k).omega_std  = std(steps(k).omega_ss);
end

%% summary table (sorted by U_cmd)

valid_idx       = find([steps.valid]);
[~, ord]        = sort([steps(valid_idx).U_cmd]);
sorted_idx      = valid_idx(ord);

fprintf('\n%-6s %-10s %-10s %-10s %-10s %-18s %-8s\n', ...
    'Step','U_cmd(V)','V_mean(V)','I_mean(A)','I_std(A)','omega_mean(rad/s)','CV_I(%)');
fprintf('%s\n', repmat('-',1,80));
for k = sorted_idx
    CV = 100 * steps(k).I_std / steps(k).I_mean;
    fprintf('  %-4d %-10.3f %-10.4f %-10.4f %-10.4f %-18.4f %-8.2f\n', ...
        k, steps(k).U_cmd, steps(k).V_mean, steps(k).I_mean, ...
        steps(k).I_std, steps(k).omega_mean, CV);
end

%% PSDs

figure;
[pxx_V, f_V] = pwelch(V_filt, hanning(4096), 2048, 4096, Fs);
semilogy(f_V, pxx_V, 'Color', [0.8 0.5 0.1], 'LineWidth', 1.2);
xlabel('f (Hz)'); ylabel('PSD (V²/Hz)'); title('PSD — V_{motor}');
grid on; xlim([0 Fs/2]);
exportgraphics(gcf, [exp_name '_voltage_psd.png'], 'Resolution', 300);

figure;
[pxx_I, f_I] = pwelch(I_all, hanning(4096), 2048, 4096, Fs);
semilogy(f_I, pxx_I, 'Color', [0.2 0.4 1], 'LineWidth', 1.2);
xlabel('f (Hz)'); ylabel('PSD (A²/Hz)'); title('PSD — current (raw)');
grid on; xlim([0 Fs/2]);
xline(2000, 'r--', 'LineWidth', 1.2, 'Label', 'f_c = 2000 Hz');
exportgraphics(gcf, [exp_name '_current_psd_line.png'], 'Resolution', 300);

figure;
[pxx_If, f_If] = pwelch(I_filt, hanning(4096), 2048, 4096, Fs);
semilogy(f_I,  pxx_I,  'Color', [0.6 0.6 1], 'LineWidth', 1.0); hold on;
semilogy(f_If, pxx_If, 'Color', [0.2 0.4 1], 'LineWidth', 1.4);
xline(1200, 'r--', 'LineWidth', 1.2, 'Label', 'f_c = 1200 Hz');
xlabel('f (Hz)'); ylabel('PSD (A²/Hz)'); title('PSD — current raw vs filtered');
legend('raw','filtered'); grid on; xlim([0 Fs/2]);
exportgraphics(gcf, [exp_name '_current_filtered_line.png'], 'Resolution', 300);

%% verification overlays

figure;
plot(t, I_filt, 'b', 'LineWidth', 0.8); hold on;
for k = 1:N_steps
    plot([steps(k).t_ss_start steps(k).t_ss_end], ...
         [steps(k).I_mean     steps(k).I_mean], 'r-', 'LineWidth', 2.5);
    text(steps(k).t_ss_start, steps(k).I_mean + 0.02, ...
         sprintf('S%d: %.3fA', k, steps(k).I_mean), 'FontSize', 8, 'Color', 'r');
end
xlabel('t (s)'); ylabel('I (A)'); title('current — SS means'); grid on;

figure;
plot(t, omega, 'Color', [0.2 0.7 0.3], 'LineWidth', 0.8); hold on;
for k = 1:N_steps
    plot([steps(k).t_ss_start steps(k).t_ss_end], ...
         [steps(k).omega_mean steps(k).omega_mean], 'r-', 'LineWidth', 2.5);
    text(steps(k).t_ss_start, steps(k).omega_mean + 1, ...
         sprintf('S%d: %.1f', k, steps(k).omega_mean), 'FontSize', 8, 'Color', 'r');
end
xlabel('t (s)'); ylabel('\omega (rad/s)'); title('speed — SS means'); grid on;

figure;
plot(t, V_filt, 'Color', [0.8 0.5 0.1], 'LineWidth', 0.8); hold on;
for k = 1:N_steps
    plot([steps(k).t_ss_start steps(k).t_ss_end], ...
         [steps(k).V_mean     steps(k).V_mean], 'r-', 'LineWidth', 2.5);
    text(steps(k).t_ss_start, steps(k).V_mean + 0.1, ...
         sprintf('S%d: %.2fV', k, steps(k).V_mean), 'FontSize', 8, 'Color', 'r');
end
xlabel('t (s)'); ylabel('V (V)'); title('motor voltage — SS means'); grid on;

%% noise vs speed scatter

omega_means = [steps.omega_mean];
I_stds      = [steps.I_std];

figure;
scatter(omega_means, I_stds, 80, 'r', 'filled'); hold on;
for k = 1:N_steps
    text(steps(k).omega_mean + 0.3, steps(k).I_std, ...
         sprintf('S%d (%.1fV)', k, steps(k).U_cmd), 'FontSize', 9);
end
xlabel('\omega_{mean} (rad/s)'); ylabel('\sigma_I (A)');
title('current noise std vs speed'); grid on;
exportgraphics(gcf, [exp_name '_noise_vs_speed.png'], 'Resolution', 300);

%% noise histograms per step

for k = sorted_idx
    noise = steps(k).I_ss_raw - mean(steps(k).I_ss_raw);
    sigma = std(noise);

    figure;
    histogram(noise, 80, 'Normalization', 'pdf', ...
        'FaceColor', [0.2 0.5 1], 'EdgeColor', 'none'); hold on;

    [f, xi] = ksdensity(noise);
    plot(xi, f, 'b-', 'LineWidth', 2);

    x_range = linspace(min(noise), max(noise), 500);
    gauss   = (1/(sigma*sqrt(2*pi))) * exp(-x_range.^2 / (2*sigma^2));
    plot(x_range, gauss, 'r-', 'LineWidth', 2);

    xlabel('current noise (A)'); ylabel('PDF');
    title(sprintf('noise dist — step %d (%.1fV)  |  \\sigma = %.4f A', ...
        k, steps(k).U_cmd, sigma));
    legend('measured','KDE','gaussian'); grid on;
    exportgraphics(gcf, sprintf('%s_noise_dist_%.1fV.png', exp_name, steps(k).U_cmd), ...
        'Resolution', 300);
end
%%
%% export

matlab.internal.liveeditor.openAndConvert('noise_corr_test.mlx', 'noise_corr_test.m');
matlab.internal.liveeditor.openAndConvert('noise_corr_test.mlx', 'noise_corr_test.pdf');
fprintf('exported .m and .pdf\n');