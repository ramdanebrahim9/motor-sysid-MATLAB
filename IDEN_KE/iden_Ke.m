%% ===============================
% Ke IDENTIFICATION — DC MOTOR + GEARBOX
% ===============================
%
% EXPERIMENT SETUP:
%   Motor runs at steady state under constant voltage (no load).
%   Encoder on MOTOR shaft → gives omega_m (motor speed).
%   Gearbox ratio Nx = omega_m / omega_out
%
% ELECTRICAL MODEL (steady state — dI/dt = 0):
%
%   V = R*I + Ke*omega_m
%   → Ke = (V - R*I) / omega_m
%
%   R is known from locked-rotor experiment (EXP_43–49).
%   V and I measured at steady state — no dynamics involved.
%
% REFERENCE FRAME:
%   omega saved as OUTPUT SHAFT speed (omega_m / Nx).
%   Therefore Ke identified here = Ke_out = Ke_motor * Nx
%   This is consistent with controller frame (always output shaft).
%
% SIGN CONVENTION:
%   Clockwise rotation  → +V, +I, +Ke  (file_ids 94:100)
%   Anti-clockwise      → -V, -I, -Ke  (file_ids 101:105)
%   abs(omega) used → Ke always positive regardless of direction.
%
% ===============================

clc; clear;

%% settings

file_ids = 94:100;   % CW rotation — +V, +I, +Ke
% file_ids = 101:105;  % CCW — flip signs

MAGIC  = hex2dec('ABCD1234');
Nx     = 13.7335;    % gear ratio: omega_motor = Nx * omega_out
Ts     = 50e-6;
Fs     = 1/Ts;
R      = 1.438907;   % [Ohm] from locked-rotor experiment

% current — heavy filter, PWM noise is brutal at steady state
[b_I, a_I] = butter(6, 200/(Fs/2), 'low');

% speed — light filter, Ke is SS so no need to push it
[bw, aw]   = butter(4, 7/(Fs/2),   'low');

t_ss_start = 5.0;   % [s] steady-state snapshot window
t_ss_end   = 5.5;

%% load, process, save, plot

for k = 1:length(file_ids)

    fid_num  = file_ids(k);
    filename = sprintf('EXP_%d.bin', fid_num);

    fid = fopen(filename, 'rb');
    if fid == -1, warning('cannot open %s', filename); continue; end
    fprintf('reading %s ...\n', filename);

    Va_all = []; Vb_all = []; I_all = []; ticks_all = [];
    block  = 0;

    while ~feof(fid)
        magic = fread(fid, 1, 'uint32');  if isempty(magic), break; end
        version = fread(fid, 1, 'uint32'); %#ok<NASGU>
        count   = fread(fid, 1, 'uint32'); if isempty(count), break; end

        if magic ~= MAGIC
            warning('magic mismatch %s block %d', filename, block); break;
        end
        block = block + 1;

        u       = fread(fid, count, 'float32'); %#ok<NASGU>
        Va      = fread(fid, count, 'float32');
        Vb      = fread(fid, count, 'float32');
        current = fread(fid, count, 'float32');
        ticks   = fread(fid, count, 'int32');

        Va_all    = [Va_all;    Va];
        Vb_all    = [Vb_all;    Vb];
        I_all     = [I_all;     current];
        ticks_all = [ticks_all; ticks];
    end
    fclose(fid);

    N      = length(I_all);
    t      = (0:N-1)' * Ts;
    Vmotor = Vb_all - Va_all;

    I_filt    = filtfilt(b_I, a_I, I_all);
    omega_raw = [0; diff(ticks_all)] / Ts / 64 * (2*pi);
    omega     = abs(filtfilt(bw, aw, omega_raw)) / Nx;   % output shaft, always positive

    mat_out = sprintf('EXP_%d_Ke.mat', fid_num);
    save(mat_out, 'Vmotor', 'I_all', 'I_filt', 'omega', 't', 'Ts', 'Fs');
    fprintf('saved: %s  |  %d samples\n', mat_out, N);

    figure('Name', sprintf('EXP_%d — voltage', fid_num), 'NumberTitle', 'off');
    plot(t, Vmotor, 'b', 'LineWidth', 1.0);
    title(sprintf('EXP\\_%d — motor voltage', fid_num));
    xlabel('t (s)'); ylabel('V (V)'); grid on;

    figure('Name', sprintf('EXP_%d — current', fid_num), 'NumberTitle', 'off');
    plot(t, I_all,  'Color', [0.7 0.7 0.7], 'LineWidth', 0.8, 'DisplayName', 'raw'); hold on;
    plot(t, I_filt, 'r', 'LineWidth', 1.5, 'DisplayName', 'filt 200 Hz');
    title(sprintf('EXP\\_%d — current', fid_num));
    xlabel('t (s)'); ylabel('I (A)'); grid on; legend;

    figure('Name', sprintf('EXP_%d — speed', fid_num), 'NumberTitle', 'off');
    plot(t, omega, 'r', 'LineWidth', 1.2);
    title(sprintf('EXP\\_%d — output shaft speed', fid_num));
    xlabel('t (s)'); ylabel('\omega_{out} (rad/s)'); grid on;
end

%% steady-state snapshot + Ke

Ke_avg_all = nan(length(file_ids), 1);

for k = 1:length(file_ids)

    fid_num = file_ids(k);
    mat_in  = sprintf('EXP_%d_Ke.mat', fid_num);

    if ~isfile(mat_in), warning('missing: %s', mat_in); continue; end
    load(mat_in, 'Vmotor', 'I_filt', 'omega', 't');

    ss = t >= t_ss_start & t <= t_ss_end;

    V_avg     = mean(Vmotor(ss));
    I_avg     = mean(I_filt(ss));
    omega_avg = mean(omega(ss));
    V_std     = std(Vmotor(ss));
    I_std     = std(I_filt(ss));
    omega_std = std(omega(ss));

    Ke_avg         = (V_avg - R * I_avg) / omega_avg;
    Ke_avg_all(k)  = Ke_avg;

    fprintf('\n========================================\n');
    fprintf('EXP_%d — SS snapshot [%.1f–%.1f s]\n', fid_num, t_ss_start, t_ss_end);
    fprintf('========================================\n');

    T = table(V_avg, V_std, I_avg, I_std, omega_avg, omega_std, Ke_avg, ...
        'VariableNames', {'V_avg_V','V_std_V','I_avg_A','I_std_A','omega_avg_rads','omega_std_rads','Ke_Vrads'});
    disp(T);
end

%% global Ke

valid     = isfinite(Ke_avg_all);
Ke_global = mean(Ke_avg_all(valid));

fprintf('\n========================================\n');
fprintf('per-file Ke (output shaft frame)\n');
fprintf('========================================\n');
for k = 1:length(file_ids)
    fprintf('EXP_%d -> %.6f V·s/rad\n', file_ids(k), Ke_avg_all(k));
end
fprintf('\nKe global (output shaft) = %.6f V·s/rad\n', Ke_global);
fprintf('Ke global (motor shaft)  = %.6f V·s/rad   (÷ %.4f)\n', Ke_global/Nx, Nx);

%% export
%%
matlab.internal.liveeditor.openAndConvert('iden_ke_c.mlx', 'iden_Ke.m');
matlab.internal.liveeditor.openAndConvert('iden_ke_c.mlx', 'iden_Ke.pdf');
fprintf('exported .m and .pdf\n');