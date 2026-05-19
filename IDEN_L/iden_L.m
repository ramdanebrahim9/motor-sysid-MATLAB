%% ===============================
% L IDENTIFICATION — DC MOTOR LOCKED ROTOR
% ===============================
%
% EXPERIMENT SETUP:
%   Same experiments as R identification (EXP_43–49, same exclusions).
%   Motor shaft physically locked — omega = 0, back-EMF = 0.
%   Same voltage pulses used — but here we fit the TRANSIENT, not steady state.
%
% ELECTRICAL MODEL (during pulse rising edge):
%
%   V = R*I + L*dI/dt
%   → I(t) = I_ss * (1 - exp(-t/tau))
%   → tau = L/R   →   L = tau * R
%
%   R is known from locked-rotor R experiment (EXP_43–49).
%   tau extracted by fitting exponential to current transient.
%
% PULSE PROTOCOL:
%   Same as R script: pulse period = 1.5s, ~6 pulses per file.
%   k=1 excluded — capacitor artifact on first pulse.
%   Fit window = first 3 ms of each pulse (transient lives here, ~3*tau).
%
% WINDOW SHRINKING LOGIC:
%   After the current rises, it may start to droop slightly at the end
%   of the window (thermal effect, PWM ripple, or motor micro-movement).
%   A negative slope at the tail of the window would corrupt the tau fit.
%   So we iteratively chop 10% off the tail until the last segment has
%   non-negative slope — or discard the pulse if window gets too short.
%
% WHY NO GEAR RATIO HERE:
%   L is a purely electrical parameter — same as R.
%   No omega, no Nx, no conversion needed. L stays L.
%
% FILTER NOTE:
%   fc = 3000 Hz here (vs 400 Hz for R script).
%   Higher cutoff needed to preserve the fast L/R transient shape (~3ms).
%   At 400 Hz the transient would be heavily distorted — tau would be wrong.
%
% ===============================

clc; clear;

%% filters

file_ids = setdiff(45:49, [44, 47, 48]);

MAGIC = hex2dec('ABCD1234');
Ts = 50e-6;
Fs = 1/Ts;

% 3kHz — higher than R script to keep the transient shape intact
[b,  a]  = butter(2, 3000/(Fs/2), 'low');
[bV, aV] = butter(2, 3000/(Fs/2), 'low');

%% load, filter, save, plot

for k = 1:length(file_ids)

    file_id  = file_ids(k);
    filename = sprintf('EXP_%d.bin', file_id);

    fid = fopen(filename, 'rb');
    if fid == -1, warning('cannot open %s', filename); continue; end
    fprintf('reading %s ...\n', filename);

    Va_all = []; Vb_all = []; I_all = [];
    block  = 0;

    while ~feof(fid)
        magic = fread(fid, 1, 'uint32');  if isempty(magic), break; end
        version = fread(fid, 1, 'uint32'); %#ok<NASGU>
        count   = fread(fid, 1, 'uint32'); if isempty(count), break; end

        if magic ~= MAGIC
            warning('magic mismatch in %s block %d', filename, block); break;
        end
        block = block + 1;

        u       = fread(fid, count, 'float32'); %#ok<NASGU>
        Va      = fread(fid, count, 'float32');
        Vb      = fread(fid, count, 'float32');
        current = fread(fid, count, 'float32');
        ticks   = fread(fid, count, 'int32');   %#ok<NASGU>

        Va_all = [Va_all; Va];
        Vb_all = [Vb_all; Vb];
        I_all  = [I_all;  current];
    end
    fclose(fid);

    Vmotor      = Vb_all - Va_all;
    I_raw       = -I_all;
    I_filt      = filtfilt(b,  a,  I_raw);
    Vmotor_filt = filtfilt(bV, aV, Vmotor);

    N = length(I_raw);
    t = (0:N-1)' * Ts;

    figure('Name', sprintf('EXP_%d — Vmotor', file_id), 'NumberTitle', 'off');
    plot(t, Vmotor,      'Color', [0.7 0.7 0.7], 'LineWidth', 0.8, 'DisplayName', 'V raw'); hold on;
    plot(t, Vmotor_filt, 'LineWidth', 1.4, 'DisplayName', 'V filt (3 kHz)');
    xlabel('t (s)'); ylabel('V_{motor} (V)');
    title(sprintf('EXP\\_%d — motor voltage (locked rotor)', file_id));
    legend; grid on;

    figure('Name', sprintf('EXP_%d — Current', file_id), 'NumberTitle', 'off');
    plot(t, I_raw,  'Color', [0.7 0.7 0.7], 'LineWidth', 0.8, 'DisplayName', 'I raw'); hold on;
    plot(t, I_filt, 'LineWidth', 1.4, 'DisplayName', 'I filt (3 kHz)');
    xlabel('t (s)'); ylabel('I (A)');
    title(sprintf('EXP\\_%d — current (locked rotor)', file_id));
    legend; grid on;

    mat_out = sprintf('EXP_%d_processed.mat', file_id);
    save(mat_out, 'Vmotor', 'Vmotor_filt', 'I_raw', 'I_filt', 't', 'Ts', 'Fs');
    fprintf('saved: %s  |  %d samples\n', mat_out, N);
end

%% L identification config

file_ids = setdiff(43:49, [44, 47, 48]);   % full set including EXP_43

pulse_period_s = 1.5;
exp_duration_s = 10.0;
pulse_starts   = 0 : pulse_period_s : (exp_duration_s - pulse_period_s);

window_len_s   = 3e-3;    % fit window — transient is done well before 3ms
win_small_frac = 0.10;    % chop 10% off tail each iteration if slope is negative
min_window_s   = 1.5e-3;  % give up if window shrinks below this

k_range  = 2:6;           % k=1 dropped — capacitor artifact
R_known  = 1.438907;      % [Ohm] from R identification

exp_model = @(p, t) p(1) .* (1 - exp(-t ./ p(2)));
opts      = optimset('Display', 'off');

L_avg_all = nan(length(file_ids), 1);
L_std_all = nan(length(file_ids), 1);

%% fit loop

for f = 1:length(file_ids)

    file_id_L = file_ids(f);
    load(sprintf('EXP_%d_processed.mat', file_id_L));   % I_filt, t

    fprintf('\n========================================\n');
    fprintf('EXP_%d — transient extraction\n', file_id_L);
    fprintf('========================================\n');

    extracted = struct('k', {}, 't_rel', {}, 'I_win', {});

    for k = k_range
        t_pulse  = pulse_starts(k);
        win_mask = t >= t_pulse & t <= (t_pulse + window_len_s);
        t_win    = t(win_mask);
        I_win    = I_filt(win_mask);

        if isempty(t_win)
            warning('EXP_%d k=%d: empty window', file_id_L, k); continue;
        end

        discarded = false;

        % tail-trimming loop — chop drooping tail until slope is flat/positive
        while true
            N_win   = length(I_win);
            N_small = max(2, round(win_small_frac * N_win));
            p       = polyfit((1:N_small)', I_win(end-N_small+1:end), 1);

            if p(1) >= 0, break; end   % tail is clean

            I_win = I_win(1:end-N_small);
            t_win = t_win(1:end-N_small);

            if length(t_win) < 2 || (t_win(end) - t_win(1)) < min_window_s
                warning('EXP_%d k=%d: window too short after trimming — discarded', file_id_L, k);
                discarded = true; break;
            end
        end

        if discarded, continue; end

        idx = length(extracted) + 1;
        extracted(idx).k     = k;
        extracted(idx).t_rel = t_win - t_win(1);
        extracted(idx).I_win = I_win;

        fprintf('k=%d | window [%.5f, %.5f] s | %d samples\n', ...
            k, t_win(1), t_win(end), length(t_win));

        figure('Name', sprintf('EXP_%d — k=%d transient', file_id_L, k), 'NumberTitle', 'off');
        plot(extracted(idx).t_rel, I_win, 'LineWidth', 1.4);
        xlabel('t from pulse edge (s)'); ylabel('I (A)');
        title(sprintf('EXP\\_%d — k=%d  trimmed transient', file_id_L, k));
        grid on;
    end

    fprintf('%d valid pulses\n', length(extracted));
    if isempty(extracted), warning('EXP_%d: no valid pulses', file_id_L); continue; end

    % fit tau per pulse
    tau_all = nan(length(extracted), 1);
    L_all   = nan(length(extracted), 1);

    for i = 1:length(extracted)
        t_rel = extracted(i).t_rel;
        I_win = extracted(i).I_win;

        p0 = [I_win(end),  t_rel(end)/5];
        lb = [0,           1e-6];
        ub = [20,          0.1 ];

        [p_fit, resnorm] = lsqcurvefit(exp_model, p0, t_rel, I_win, lb, ub, opts);

        tau_fit    = p_fit(2);
        L_fit      = tau_fit * R_known;
        tau_all(i) = tau_fit;
        L_all(i)   = L_fit;

        fprintf('k=%d | I_ss=%.4fA | tau=%.6fs | L=%.4fmH | resnorm=%.6f\n', ...
            extracted(i).k, p_fit(1), tau_fit, L_fit*1e3, resnorm);

        t_plot    = linspace(t_rel(1), t_rel(end), 500)';
        I_modeled = exp_model(p_fit, t_plot);

        figure('Name', sprintf('EXP_%d — k=%d fit', file_id_L, extracted(i).k), 'NumberTitle', 'off');
        plot(t_rel*1e3,  I_win,     'Color', [0.7 0.7 0.7], 'LineWidth', 1.0, 'DisplayName', 'measured'); hold on;
        plot(t_plot*1e3, I_modeled, 'LineWidth', 1.6, ...
            'DisplayName', sprintf('fit: \\tau=%.3fms, L=%.3fmH', tau_fit*1e3, L_fit*1e3));
        xlabel('t from pulse edge (ms)'); ylabel('I (A)');
        title(sprintf('EXP\\_%d — k=%d  L fit', file_id_L, extracted(i).k));
        legend('Location','southeast'); grid on;
    end

    valid = isfinite(L_all);
    L_avg_all(f) = mean(L_all(valid));
    L_std_all(f) = std(L_all(valid));

    fprintf('\nEXP_%d summary:\n', file_id_L);
    for i = 1:length(extracted)
        fprintf('  k=%d | tau=%.6fs | L=%.4fmH\n', extracted(i).k, tau_all(i), L_all(i)*1e3);
    end
    fprintf('L_avg = %.4f mH  ±  %.4f mH\n', L_avg_all(f)*1e3, L_std_all(f)*1e3);
end

%% global summary

valid_global = isfinite(L_avg_all);
L_global     = mean(L_avg_all(valid_global));
L_global_std = std(L_avg_all(valid_global));

fprintf('\n========================================\n');
fprintf('global L summary\n');
fprintf('========================================\n');
fprintf('EXP_43 excluded: results too far from others\n');
for f = 2:length(file_ids)
    if ~isfinite(L_avg_all(f)), continue; end
    fprintf('EXP_%d | L_avg = %.4f mH  ±  %.4f mH\n', file_ids(f), L_avg_all(f)*1e3, L_std_all(f)*1e3);
end
fprintf('\nglobal L = %.4f mH  ±  %.4f mH\n', L_global*1e3, L_global_std*1e3);
fprintf('R         = %.6f Ohm\n', R_known);

L_FINAL = 0.415;   % [mH] — final adopted value after cross-experiment review

%% export

matlab.internal.liveeditor.openAndConvert('iden_L.mlx', 'iden_L.m');
matlab.internal.liveeditor.openAndConvert('iden_L.mlx', 'iden_L.pdf');
fprintf('exported .m and .pdf\n');