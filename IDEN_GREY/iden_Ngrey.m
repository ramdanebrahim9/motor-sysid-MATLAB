clc; clear;

%% batch preprocessing — EXP 150–159 (excl. 156, 157) + EXP 164
% output: EXP_###_processed.mat per file
% saved:  t, Ts, Fs, V_filt, I_filt, omega

EXP_LIST = [setdiff(150:159, [156, 157]), 164];
Ts       = 50e-6;
Fs       = 1/Ts;
PPR      = 64;
N_gear   = 13.7335;
MAGIC    = hex2dec('ABCD1234');

[bV, aV] = butter(2,  150/(Fs/2), 'low');
[bI, aI] = butter(2,  150/(Fs/2), 'low');
[bw, aw] = butter(2,    5/(Fs/2), 'low');

for EXP = EXP_LIST

    filename = sprintf('EXP_%d.bin', EXP);
    fprintf('\n--- EXP_%d ---\n', EXP);

    fid = fopen(filename, 'rb');
    if fid == -1, warning('cannot open %s — skipping', filename); continue; end

    Va_all = []; Vb_all = []; I_all = []; ticks_all = [];
    block  = 0;

    while ~feof(fid)
        magic = fread(fid, 1, 'uint32');  if isempty(magic), break; end
        fread(fid, 1, 'uint32');
        count = fread(fid, 1, 'uint32');  if isempty(count), break; end

        if magic ~= MAGIC
            warning('magic mismatch block %d — stopping', block); break;
        end
        block = block + 1;

        fread(fid, count, 'float32');              % U — not used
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
    fprintf('blocks: %d  |  samples: %d  (%.2f s)\n', block, length(I_all), length(I_all)*Ts);

    N     = length(I_all);
    t     = (0:N-1)' * Ts;
    V_raw = Vb_all - Va_all;
    I_raw = I_all;

    V_filt = filtfilt(bV, aV, V_raw);
    I_filt = filtfilt(bI, aI, I_raw);
    omega  = filtfilt(bw, aw, [0; diff(ticks_all)] / Ts / PPR * (2*pi)) / N_gear;

    figure('Name', sprintf('EXP_%d — voltage', EXP));
    plot(t, V_raw,  'b', 'LineWidth', 0.8, 'DisplayName', 'raw'); hold on;
    plot(t, V_filt, 'r', 'LineWidth', 1.5, 'DisplayName', 'filt 150 Hz');
    xlabel('t (s)'); ylabel('V (V)'); title(sprintf('EXP_%d — voltage', EXP));
    legend; grid on;

    figure('Name', sprintf('EXP_%d — current', EXP));
    plot(t, I_raw,  'b', 'LineWidth', 0.8, 'DisplayName', 'raw'); hold on;
    plot(t, I_filt, 'r', 'LineWidth', 1.5, 'DisplayName', 'filt 150 Hz');
    xlabel('t (s)'); ylabel('I (A)'); title(sprintf('EXP_%d — current', EXP));
    legend; grid on;

    figure('Name', sprintf('EXP_%d — speed', EXP));
    plot(t, omega, 'r', 'LineWidth', 1.5);
    xlabel('t (s)'); ylabel('\omega (rad/s)'); title(sprintf('EXP_%d — speed (5 Hz)', EXP));
    grid on;

    outfile = sprintf('EXP_%d_processed.mat', EXP);
    save(outfile, 't', 'Ts', 'Fs', 'V_raw', 'V_filt', 'I_raw', 'I_filt', 'omega');
    fprintf('saved: %s\n', outfile);
end
fprintf('\ndone.\n');

%% greybox identification

EXP_EST = EXP_LIST(end);
load(sprintf('EXP_%d_processed.mat', EXP_EST), 't', 'Ts', 'V_filt', 'I_filt', 'I_raw', 'omega');
V_filt = V_filt(:);  I_filt = I_filt(:);  omega = omega(:);
fprintf('loaded EXP_%d — %d samples (%.1f s)\n', EXP_EST, length(omega), length(omega)*Ts);

% decimate 20 kHz → 1 kHz
DEC    = 20;
Ts_d   = Ts * DEC;
omega_d = omega(1:DEC:end);
I_d     = I_filt(1:DEC:end);
V_d     = V_filt(1:DEC:end);
t_d     = t(1:DEC:end);
fprintf('after decimation: %d samples @ %.0f Hz\n', length(omega_d), 1/Ts_d);

% crop
T_use   = 20.0;
N_use   = min(round(T_use / Ts_d), length(omega_d));
omega_d = omega_d(1:N_use);
I_d     = I_d(1:N_use);
V_d     = V_d(1:N_use);
t_d     = t_d(1:N_use);
fprintf('cropped to %.1f s — %d samples\n', N_use*Ts_d, N_use);

% wrap as iddata
Ze = iddata([omega_d, I_d], V_d, Ts_d, ...
    'Name', sprintf('EXP_%d', EXP_EST), ...
    'OutputName', {'omega'; 'i'}, ...
    'InputName',  {'V'}, ...
    'TimeUnit',   's');

% initial parameters
R_0   = 1.438907;
L_0   = 0.415e-3;
Ke_0  = 0.132926;
J_0   = 1.263076e-04;
BJ_0  = 6.895330;
tcJ_0 = 87.2800;
tsJ_0 = 1.2 * tcJ_0;
ws_0  = 5;

% build idnlgrey
InitStates = [omega_d(1); I_d(1)];
nlgr = idnlgrey(@motor_nlgrey, [2, 1, 2], ...
    {R_0; L_0; Ke_0; J_0; BJ_0; tcJ_0; tsJ_0; ws_0}, ...
    InitStates, 0, ...
    'Name', sprintf('Motor Grey-Box EXP_%d', EXP_EST));

% parameter metadata
pnames = {'R','L','Ke','J','BJ','tcJ','tsJ','ws'};
punits = {'Ohm','H','V/(rad/s)','kg.m^2','1/s','rad/s^2','rad/s^2','rad/s'};
for k = 1:8
    nlgr.Parameters(k).Name = pnames{k};
    nlgr.Parameters(k).Unit = punits{k};
end

% bounds
tol = @(v, pct) deal(v*(1-pct/100), v*(1+pct/100));
[nlgr.Parameters(1).Minimum, nlgr.Parameters(1).Maximum] = tol(R_0,   15);
[nlgr.Parameters(2).Minimum, nlgr.Parameters(2).Maximum] = tol(L_0,   50);
[nlgr.Parameters(3).Minimum, nlgr.Parameters(3).Maximum] = tol(Ke_0,  20);
[nlgr.Parameters(5).Minimum, nlgr.Parameters(5).Maximum] = tol(BJ_0,  35);
[nlgr.Parameters(6).Minimum, nlgr.Parameters(6).Maximum] = tol(tcJ_0, 35);
nlgr.Parameters(7).Minimum = 0.8 * tcJ_0;
nlgr.Parameters(7).Maximum = 1.4 * tcJ_0;
nlgr.Parameters(8).Minimum = 0.1;
nlgr.Parameters(8).Maximum = 10;

% fixed flags
fixed = [true, true, true, true, true, false, true, true];
for k = 1:8, nlgr.Parameters(k).Fixed = fixed(k); end

% initial states
nlgr = setinit(nlgr, 'Name',  {'omega', 'i'});
nlgr = setinit(nlgr, 'Unit',  {'rad/s', 'A'});
nlgr = setinit(nlgr, 'Fixed', {true, true});

% solver + estimation options
nlgr.SimulationOptions.AbsTol = 1e-4;
nlgr.SimulationOptions.RelTol = 1e-3;
opt = nlgreyestOptions('Display', 'off');
opt.SearchOptions.MaxIterations = 7;
opt.OutputWeight = diag([1, 20]);

% run
fprintf('\nrunning nlgreyest ...\n');
tic;
nlgr_est = nlgreyest(Ze, nlgr, opt);
fprintf('done in %.1f s\n', toc);

% print results
init_vals = [R_0, L_0, Ke_0, J_0, BJ_0, tcJ_0, tsJ_0, ws_0];
cov_mat   = nlgr_est.Report.Parameters.FreeParCovariance;
free_idx  = 0;

fprintf('\nNLGREY RESULTS — EXP_%d\n', EXP_EST);
fprintf('%s\n', repmat('-',1,55));
fprintf('  param |   initial  | estimated  |  std\n');
fprintf('%s\n', repmat('-',1,55));
for k = 1:8
    p = nlgr_est.Parameters(k);
    if p.Fixed
        fprintf('  %4s  | %+10.6f | %+10.6f |  (fixed)\n', pnames{k}, init_vals(k), p.Value);
    else
        free_idx = free_idx + 1;
        fprintf('  %4s  | %+10.6f | %+10.6f | %10.6f\n', pnames{k}, init_vals(k), p.Value, ...
            sqrt(cov_mat(free_idx, free_idx)));
    end
end

fit = nlgr_est.Report.Fit.FitPercent;
fprintf('\n  fit omega : %.2f%%\n', fit(1));
fprintf('  fit i     : %.2f%%\n',  fit(2));
fprintf('  stop      : %s\n',      nlgr_est.Report.Termination.WhyStop);
fprintf('  iters     : %d\n',      nlgr_est.Report.Termination.Iterations);
%%
clc;clear
%% validation plots — all experiments
EXP_LIST = [setdiff(150:159, [156, 157]), 164];
T_use   = 20.0;
DEC_plot = 5;   % 20 kHz → 4 kHz
%% setup for validation plots (standalone run)

load('nl_greybox_results_7.mat', 'nlgr_est', 'EXP_EST', 'Ts');
fprintf('loaded nlgr_est from nl_greybox_results_7.mat\n');
fprintf('EXP_EST = %d  |  Ts = %.2e s\n', EXP_EST, Ts);

for idx = 1:length(EXP_LIST)
    exp_num = EXP_LIST(idx);
    load(sprintf('EXP_%d_processed.mat', exp_num), 't', 'Ts', 'V_filt', 'I_filt', 'I_raw', 'omega');

    V_tmp     = V_filt(:);
    I_tmp     = I_filt(:);
    I_raw_tmp = I_raw(:);
    w_tmp     = omega(:);

    N_tmp     = min(round(T_use / Ts), length(w_tmp));
    w_tmp     = w_tmp(1:N_tmp);
    I_tmp     = I_tmp(1:N_tmp);
    I_raw_tmp = I_raw_tmp(1:N_tmp);
    V_tmp     = V_tmp(1:N_tmp);

    % extra voltage filter for plotting only
    [bV2, aV2] = butter(4, 30/(1/Ts * 0.5), 'low');
    V_tmp = filtfilt(bV2, aV2, V_tmp);

    w_tmp     = w_tmp(1:DEC_plot:end);
    I_tmp     = I_tmp(1:DEC_plot:end);
    I_raw_tmp = I_raw_tmp(1:DEC_plot:end);
    V_tmp     = V_tmp(1:DEC_plot:end);
    Ts_plot   = Ts * DEC_plot;

    Z_tmp = iddata([w_tmp, I_tmp], V_tmp, Ts_plot, ...
        'Name', sprintf('EXP_%d', exp_num), ...
        'OutputName', {'omega'; 'i'}, ...
        'InputName',  {'V'}, ...
        'TimeUnit',   's');

    nlgr_plot = nlgr_est;
    nlgr_plot = setinit(nlgr_plot, 'Value', {w_tmp(1); I_tmp(1)});

    label = sprintf('EXP_%d', exp_num);
    if exp_num == EXP_EST, label = [label, ' [EST]']; end

    motor_compare(Z_tmp, nlgr_plot, label, I_raw_tmp);
end
%%
%% export

matlab.internal.liveeditor.openAndConvert('iden_grey_7.mlx', 'iden_Ngrey.m');
matlab.internal.liveeditor.openAndConvert('iden_grey_7.mlx', 'iden_Ngrey.pdf');
fprintf('exported .m and .pdf\n');