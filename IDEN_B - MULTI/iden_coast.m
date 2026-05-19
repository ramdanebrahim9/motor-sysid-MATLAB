%% ===============================
% COASTDOWN IDENTIFICATION — DC MOTOR + DUMMY LOAD MOTOR + GEARBOX
% ===============================
%
% EXPERIMENT SETUP:
%   Two identical motors mechanically coupled on the same shaft.
%   MOTOR 1: driven motor — encoder on motor shaft → gives omega_m.
%   MOTOR 2: dummy load only — terminals open, no electrical connection.
%             Acts purely as extra inertia + viscous damping (Beff, Jeff).
%             Its friction collapses into the black-box parameters.
%   Gearbox ratio Nx = omega_m / omega_out
%
% MECHANICAL MODEL (motor shaft frame):
%
%   J_total * dω_m/dt = -B_total * ω_m - τ_c_total * sgn(ω_m)
%
%   Where:
%       J_total = J_motor1 + J_motor2   (both rotors on same shaft)
%       B_total = B_motor1 + B_motor2   (both friction lumped together)
%       τ_c_total = τ_c1 + τ_c2        (both Coulomb terms lumped)
%
%   During coastdown: V=0, I=0 → no torque input, pure friction decay.
%   Motor 2 open terminals → no back-EMF braking, purely mechanical drag.
%
%   Solution:
%   ω_m(t) = (ω_0 + (τ_c/J)/(B/J)) * exp(-(B/J)*t) - (τ_c/J)/(B/J)
%
%   idgrey identifies:
%       p1 = B_total/J_total      [1/s]
%       p2 = τ_c_total/J_total    [rad/s²]
%   both in MOTOR SHAFT frame — full black box, no separation needed.
%
% CONVERSION TO OUTPUT SHAFT:
%
%   Define:  ω_out = ω_m / Nx
%   Then:    dω_out/dt = (1/Nx) * dω_m/dt
%
%   Substitute dω_m/dt = -(B/J)*ω_m - (τ_c/J):
%
%   dω_out/dt = (1/Nx) * (-(B/J)*Nx*ω_out - (τ_c/J))
%             = -(B/J)*ω_out - (τ_c/(Nx*J))
%
%   So in output shaft frame:
%       p1_out = B/J              → UNCHANGED  (Nx² cancels in B_eff/J_eff)
%       p2_out = τ_c/(Nx*J)      → divide p2 by Nx
%
% ===============================

clc; clear;

%% settings

file_ids = setdiff(125:133, [128, 129, 130, 132]);

Nx = 13.7335;
Ts = 50e-6;
Fs = 1/Ts;
MAGIC = hex2dec('ABCD1234');

t_ss_ref_start      = 3.7;    % SS window before cutoff — to get omega_ref
t_ss_ref_end        = 4.4;
t_search_start      = 4.5;    % start looking for cutoff after this
drop_threshold      = 0.85;   % cutoff = omega drops below 85% of omega_ref
t_skip_after_cutoff = 0.05;   % skip inductive spike right after cutoff
omega_min_fit       = 10;     % [rad/s] stop fitting near stall — encoder gets noisy

% current filter — not used in fit, saved for reference
[b_I, a_I] = butter(6, 200/(Fs/2), 'low');

% speed — light filter on encoder differentiation
[bw, aw]   = butter(4, 15/(Fs/2), 'low');

%% load, process, save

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
    I_filt = filtfilt(b_I, a_I, I_all);

    % motor shaft speed — no /Nx, identification runs in motor frame
    omega_raw = [0; diff(ticks_all)] / Ts / 64 * (2*pi);
    omega     = abs(filtfilt(bw, aw, omega_raw));

    mat_out = sprintf('EXP_%d_coast.mat', fid_num);
    save(mat_out, 'I_all', 'I_filt', 'omega', 't', 'Ts', 'Fs');
    fprintf('saved: %s  |  %d samples\n', mat_out, N);
end
fprintf('all .mat files ready\n');

%% extract coastdown windows

t_coast_all     = cell(length(file_ids), 1);
omega_coast_all = cell(length(file_ids), 1);
valid_mask      = false(length(file_ids), 1);

for k = 1:length(file_ids)

    fid_num = file_ids(k);
    mat_in  = sprintf('EXP_%d_coast.mat', fid_num);

    if ~isfile(mat_in), warning('missing: %s', mat_in); continue; end
    load(mat_in, 'omega', 't');

    omega_ref   = mean(omega(t >= t_ss_ref_start & t <= t_ss_ref_end));
    search_mask = t >= t_search_start;
    cut_idx     = find(search_mask & omega < drop_threshold * omega_ref, 1, 'first');

    if isempty(cut_idx)
        warning('EXP_%d: cutoff not found', fid_num); continue;
    end
    fprintf('EXP_%d — cutoff at t=%.4fs  (omega=%.1f rad/s)\n', fid_num, t(cut_idx), omega(cut_idx));

    i0 = cut_idx + round(t_skip_after_cutoff / Ts);
    i1 = find(omega < omega_min_fit, 1, 'first');
    if isempty(i1), i1 = length(omega); end

    if i0 >= i1, warning('EXP_%d: window too short', fid_num); continue; end

    t_c   = t(i0:i1);
    om_c  = omega(i0:i1);
    t_c   = t_c - t_c(1);   % reset to 0

    t_coast_all{k}     = t_c;
    omega_coast_all{k} = om_c;
    valid_mask(k)      = true;
end

fprintf('%d/%d files valid\n', sum(valid_mask), length(file_ids));

%% plot all coastdown windows

figure('Name', 'all coastdown windows');
hold on;
colors = lines(length(file_ids));
for k = 1:length(file_ids)
    if ~valid_mask(k), continue; end
    plot(t_coast_all{k}, omega_coast_all{k}, 'Color', colors(k,:), 'LineWidth', 1.2, ...
        'DisplayName', sprintf('EXP\\_%d  (\\omega_0=%.0f)', file_ids(k), omega_coast_all{k}(1)));
end
xlabel('t from cutoff (s)'); ylabel('\omega_m (rad/s) — motor shaft');
title('coastdown windows — all experiments'); grid on; legend('Location','northeast');

%% idgrey fit
%
% dω/dt = -p1*ω - p2*1
%   p1 = B/J     [1/s]
%   p2 = τ_c/J   [rad/s²]
% dummy constant input carries the Coulomb term

sys0 = idgrey(@coastDownODE, {7.0, 600.0}, 'c', {}, 0);
sys0.Structure.Parameters(1).Minimum = 0.01;
sys0.Structure.Parameters(1).Maximum = 100;
sys0.Structure.Parameters(2).Minimum = 0.0;
sys0.Structure.Parameters(2).Maximum = 1000;

opts = greyestOptions('Display', 'off', 'DisturbanceModel', 'none');

BoverJ_grey  = nan(length(file_ids), 1);
TcoverJ_grey = nan(length(file_ids), 1);
std_BoverJ   = nan(length(file_ids), 1);
std_TcoverJ  = nan(length(file_ids), 1);
cov_all      = cell(length(file_ids), 1);
fit_pct_all  = nan(length(file_ids), 1);
mse_all      = nan(length(file_ids), 1);

for k = 1:length(file_ids)
    if ~valid_mask(k), continue; end

    t_c  = t_coast_all{k};
    om_c = omega_coast_all{k};

    data    = iddata(om_c, ones(length(t_c), 1), Ts, ...
                'OutputName','omega', 'InputName','u_coulomb');
    sys_est = greyest(data, sys0, opts);

    BoverJ_grey(k)  = sys_est.Structure.Parameters(1).Value;
    TcoverJ_grey(k) = sys_est.Structure.Parameters(2).Value;

    C = getcov(sys_est);
    cov_all{k}     = C;
    std_BoverJ(k)  = sqrt(C(1,1));
    std_TcoverJ(k) = sqrt(C(2,2));
    fit_pct_all(k) = sys_est.Report.Fit.FitPercent;
    mse_all(k)     = sys_est.Report.Fit.MSE;

    fprintf('EXP_%d — B/J=%.4f±%.4f  tau_c/J=%.4f±%.4f  fit=%.1f%%\n', ...
        file_ids(k), BoverJ_grey(k), std_BoverJ(k), TcoverJ_grey(k), std_TcoverJ(k), fit_pct_all(k));
end

%% per-file summary

valid_grey = isfinite(BoverJ_grey);

fprintf('\nper-file results (motor shaft, dual motor)\n');
fprintf('%s\n', repmat('-',1,60));
for k = 1:length(file_ids)
    if ~valid_mask(k), continue; end
    C    = cov_all{k};
    corr = C(1,2) / sqrt(C(1,1)*C(2,2));
    fprintf('EXP_%d\n', file_ids(k));
    fprintf('  B/J     = %.6f  std=%.6f\n', BoverJ_grey(k),  std_BoverJ(k));
    fprintf('  tau_c/J = %.6f  std=%.6f\n', TcoverJ_grey(k), std_TcoverJ(k));
    fprintf('  cov(p1,p2)=%.6f  corr=%.4f  fit=%.2f%%  MSE=%.6f\n', C(1,2), corr, fit_pct_all(k), mse_all(k));
end

fprintf('\nglobal avg (motor shaft)\n');
fprintf('  B/J     = %.6f  ±  %.6f\n', mean(BoverJ_grey(valid_grey)),  std(BoverJ_grey(valid_grey)));
fprintf('  tau_c/J = %.6f  ±  %.6f\n', mean(TcoverJ_grey(valid_grey)), std(TcoverJ_grey(valid_grey)));
fprintf('  avg fit = %.2f%%\n', mean(fit_pct_all(valid_grey)));

%% per-file model vs measured

figure('Name', 'per-file model vs measured');
hold on; colors = lines(length(file_ids));
for k = 1:length(file_ids)
    if ~valid_mask(k), continue; end
    t_c  = t_coast_all{k};
    om_c = omega_coast_all{k};
    BJ   = BoverJ_grey(k);
    TcJ  = TcoverJ_grey(k);
    om_model = (om_c(1) + TcJ/BJ) .* exp(-BJ .* t_c) - TcJ/BJ;
    plot(t_c, om_c,      '-',  'Color', colors(k,:), 'LineWidth', 1.2, ...
        'DisplayName', sprintf('EXP\\_%d measured', file_ids(k)));
    plot(t_c, om_model,  '--', 'Color', colors(k,:), 'LineWidth', 1.5, ...
        'DisplayName', sprintf('EXP\\_%d  B/J=%.2f  \\tau_c/J=%.1f', file_ids(k), BJ, TcJ));
end
xlabel('t from cutoff (s)'); ylabel('\omega_m (rad/s)');
title('per-file idgrey model vs measured (motor shaft)'); grid on; legend('Location','northeast');

%% weighted average (by fit %)

weights              = fit_pct_all;
weights(~valid_mask) = 0;
w_norm               = weights / sum(weights);

BoverJ_wavg  = sum(w_norm .* BoverJ_grey,  'omitnan');
TcoverJ_wavg = sum(w_norm .* TcoverJ_grey, 'omitnan');

fprintf('\nweighted avg (motor shaft)\n');
for k = 1:length(file_ids)
    if ~valid_mask(k), continue; end
    fprintf('  EXP_%d  w=%.4f  fit=%.2f%%\n', file_ids(k), w_norm(k), fit_pct_all(k));
end
fprintf('B/J     = %.6f  1/s\n',    BoverJ_wavg);
fprintf('tau_c/J = %.6f  rad/s²\n', TcoverJ_wavg);

%% global model vs each experiment

figure('Name', 'weighted global model vs each EXP');
hold on; colors = lines(length(file_ids));
for k = 1:length(file_ids)
    if ~valid_mask(k), continue; end
    t_c      = t_coast_all{k};
    om_c     = omega_coast_all{k};
    om_glob  = (om_c(1) + TcoverJ_wavg/BoverJ_wavg) .* exp(-BoverJ_wavg .* t_c) - TcoverJ_wavg/BoverJ_wavg;
    plot(t_c, om_c,    '-',  'Color', colors(k,:), 'LineWidth', 1.2, ...
        'DisplayName', sprintf('EXP\\_%d measured', file_ids(k)));
    plot(t_c, om_glob, '--', 'Color', colors(k,:), 'LineWidth', 1.6, ...
        'DisplayName', sprintf('EXP\\_%d global (\\omega_0=%.0f)', file_ids(k), om_c(1)));
end
xlabel('t from cutoff (s)'); ylabel('\omega_m (rad/s)');
title(sprintf('weighted global model  |  B/J=%.3f  \\tau_c/J=%.1f  (motor shaft)', BoverJ_wavg, TcoverJ_wavg));
grid on; legend('Location','northeast');

%% convert to output shaft
%
% p1_out = B/J        → unchanged (Nx² cancels)
% p2_out = τ_c/J / Nx → divide by Nx

BoverJ_out  = BoverJ_wavg;
TcoverJ_out = TcoverJ_wavg / Nx;

fprintf('\noutput shaft parameters (dual motor black box)\n');
fprintf('%s\n', repmat('-',1,50));
fprintf('Nx              = %.4f\n',   Nx);
fprintf('B/J  (motor)    = %.6f  1/s\n',    BoverJ_wavg);
fprintf('τ_c/J (motor)   = %.6f  rad/s²\n', TcoverJ_wavg);
fprintf('B/J  (output)   = %.6f  1/s      (unchanged)\n', BoverJ_out);
fprintf('τ_c/J (output)  = %.6f  rad/s²   (÷ %.4f)\n',   TcoverJ_out, Nx);
%%
%% export

matlab.internal.liveeditor.openAndConvert('IDEN_B_GB_MULTI.mlx', 'iden_coast.m');
matlab.internal.liveeditor.openAndConvert('IDEN_B_GB_MULTI.mlx', 'iden_coast.pdf');
fprintf('exported .m and .pdf\n');