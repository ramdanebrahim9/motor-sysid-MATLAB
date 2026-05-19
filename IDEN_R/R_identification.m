%% ===============================
% R IDENTIFICATION — DC MOTOR LOCKED ROTOR
% ===============================
%
% EXPERIMENT SETUP:
%   Motor shaft is physically locked (cannot rotate) — omega = 0.
%   Short voltage pulses applied repeatedly → current rises, settles.
%   At steady state of each pulse: back-EMF = 0 (no rotation).
%   Therefore: V = R*I  →  R = V/I
%
% PULSE PROTOCOL:
%   Pulse period = 1.5 s
%   Experiment duration = 10 s  →  ~6 pulses total (k=1..6)
%   Measurement window = 25–30 ms into each pulse (motor settled, no transient)
%   k=1 excluded from average — first pulse has capacitor charge-up artifact.
%   R_avg computed from k=2..6 only.
%
% WHY NO GEAR RATIO HERE:
%   R is a purely electrical parameter — lives between the motor terminals.
%   Gearbox is mechanical, downstream of the electrical circuit.
%   No omega, no Nx, no conversion needed. R stays R.
%
% SIGN NOTE:
%   I_raw = -I_all  → current sign convention flipped to match motor positive direction.
%
% ===============================

clc; clear;

%% filters

file_ids = setdiff(43:49, [44, 47, 48]);   % EXP_44, 47, 48 excluded (bad data)

MAGIC = hex2dec('ABCD1234');
Ts = 50e-6;
Fs = 1/Ts;

% 6th-order Butterworth at 400 Hz for current — kills PWM noise, keeps settling shape
[b,  a]  = butter(6, 400/(Fs/2), 'low');
[bV, aV] = butter(3, 400/(Fs/2), 'low');   % matched for voltage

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
    I_raw       = -I_all;                    % sign flip
    I_filt      = filtfilt(b,  a,  I_raw);
    Vmotor_filt = filtfilt(bV, aV, Vmotor);

    N = length(I_raw);
    t = (0:N-1)' * Ts;

    figure('Name', sprintf('EXP_%d — Vmotor', file_id), 'NumberTitle', 'off');
    plot(t, Vmotor,      'Color', [0.7 0.7 0.7], 'LineWidth', 0.8, 'DisplayName', 'V raw'); hold on;
    plot(t, Vmotor_filt, 'LineWidth', 1.4, 'DisplayName', 'V filt (400 Hz)');
    xlabel('t (s)'); ylabel('V_{motor} (V)');
    title(sprintf('EXP\\_%d — motor voltage (locked rotor)', file_id));
    legend; grid on;

    figure('Name', sprintf('EXP_%d — Current', file_id), 'NumberTitle', 'off');
    plot(t, I_raw,  'Color', [0.7 0.7 0.7], 'LineWidth', 0.8, 'DisplayName', 'I raw'); hold on;
    plot(t, I_filt, 'LineWidth', 1.4, 'DisplayName', 'I filt (400 Hz)');
    xlabel('t (s)'); ylabel('I (A)');
    title(sprintf('EXP\\_%d — current (locked rotor)', file_id));
    legend; grid on;

    mat_out = sprintf('EXP_%d_processed.mat', file_id);
    save(mat_out, 'Vmotor', 'Vmotor_filt', 'I_raw', 'I_filt', 't', 'Ts', 'Fs');
    fprintf('saved: %s  |  %d samples\n', mat_out, N);
end
fprintf('done.\n');

%% R extraction config

pulse_period_s = 1.5;
exp_duration_s = 10.0;
window_start_s = 25e-3;   % well past L/R transient (~3 ms)
window_end_s   = 30e-3;

pulse_starts = 0 : pulse_period_s : (exp_duration_s - pulse_period_s);

R_avg_all = nan(length(file_ids), 1);

%% extract R per pulse per file

for f = 1:length(file_ids)

    file_id = file_ids(f);
    load(sprintf('EXP_%d_processed.mat', file_id));   % Vmotor_filt, I_filt, t

    samples = struct('t_center', {}, 'voltage', {}, 'current', {}, 'R', {});

    for k = 1:length(pulse_starts)
        mask = t >= pulse_starts(k) + window_start_s & ...
               t <= pulse_starts(k) + window_end_s;

        if ~any(mask), warning('empty window EXP_%d k=%d', file_id, k); continue; end

        V_avg = mean(Vmotor_filt(mask));
        I_avg = mean(I_filt(mask));

        samples(k).t_center = pulse_starts(k) + (window_start_s + window_end_s)/2;
        samples(k).voltage  = V_avg;
        samples(k).current  = I_avg;
        samples(k).R        = V_avg / I_avg;
    end

    fprintf('\n========================================\n');
    fprintf('EXP_%d\n', file_id);
    fprintf('========================================\n');
    fprintf('windowed samples (%.0f–%.0f ms)\n', window_start_s*1e3, window_end_s*1e3);

    for k = 1:length(samples)
        fprintf('k=%d | t=%.4fs | V=%.6fV | I=%.6fA | R=%.6f Ohm\n', ...
            k, samples(k).t_center, samples(k).voltage, samples(k).current, samples(k).R);
    end

    % k=1 dropped — capacitor artifact biases R high on first pulse
    T        = struct2table(samples);
    R_subset = T.R(2:end);
    R_avg    = mean(R_subset(isfinite(R_subset)));
    T.R_avg  = repmat(R_avg, height(T), 1);

    disp(T);
    fprintf('R_avg EXP_%d (k=2..6) = %.6f Ohm\n', file_id, R_avg);

    R_avg_all(f) = R_avg;
    save(sprintf('EXP_%d_locked_rotor_points.mat', file_id), 'samples', 'T', 'R_avg');
end

%% global average

valid = isfinite(R_avg_all);
R_avg_global = mean(R_avg_all(valid));

fprintf('\n========================================\n');
fprintf('file-level R_avg (k=2..6)\n');
fprintf('========================================\n');
for f = 1:length(file_ids)
    fprintf('EXP_%d -> %.6f Ohm\n', file_ids(f), R_avg_all(f));
end
fprintf('\nglobal avg R = %.6f Ohm\n', R_avg_global);
%%
% export to .m
matlab.internal.liveeditor.openAndConvert('iden_R.mlx', 'R_identification.m')

% export to PDF
matlab.internal.liveeditor.openAndConvert('iden_R.mlx', 'R_identification.pdf')