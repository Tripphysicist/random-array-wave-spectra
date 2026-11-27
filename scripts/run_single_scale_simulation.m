function results = run_single_scale_simulation(case_type, subcase, N, scale_idx, out_dir, varargin)
% RUN_SINGLE_SCALE_SIMULATION
% Modular, vectorized simulation worker for the comprehensive random array study.
% Supports:
%   - Spreading sweeps ('spread': 'cos2', 'cos6', 'cos20')
%   - Period sweeps ('period': 4, 6, 10, 14)
%   - Crossing seas ('crossing': 'cross60', 'cross90')
%   - Mixed sea ('mixed': 'swell_wind')
%   - High-freq bimodal ('bimodal': 'ewans')
%   - Deterministic benchmarks ('reference': 'regular_polygon', 'centered_circle', 'linear')
%
% Generates exact 64-band frequency-directional spectra and saves:
%   - sampledDirectionConf (90 x waveFieldEnsemble x particleEnsemble)
%   - sampledEnsembleSpectrum (90 x 64 x particleEnsemble) [Full 2D E(f, theta)]
%   - Array coordinates, co-array anisotropy, and error metrics.

% Ensure code and dependencies are on path
repoDir = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(repoDir, 'src')));

% Parse optional parameters
p = inputParser;
addParameter(p, 'waveFieldEnsemble', 30, @isnumeric);
addParameter(p, 'particleEnsemble', 100, @isnumeric);
addParameter(p, 'estimator', 'BDM', @ischar);
addParameter(p, 'saveFull2D', true, @islogical);
addParameter(p, 'samplingMinutes', 30, @isnumeric);
addParameter(p, 'dt', 0.25, @isnumeric);
parse(p, varargin{:});

waveFieldEnsemble = p.Results.waveFieldEnsemble;
particleEnsemble  = p.Results.particleEnsemble;
dMethod           = p.Results.estimator;
saveFull2D        = p.Results.saveFull2D;
samplingMinutes   = p.Results.samplingMinutes;
dt                = p.Results.dt;

if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% 1. Dimensionless Scale Grid
scale = logspace(-4, 1, 11);
current_scale = scale(scale_idx);

% Prune extreme scales 10 & 11 (l* = 3.16, 10.0) per computational budget optimization
% The optimal operating band is l* ~ 0.05-0.3; asymptotic breakdown is fully characterized by l* = 1.0 (scale 9).
saveName = fullfile(out_dir, sprintf('%s_%s_N%02d_scale_%02d.mat', ...
    case_type, string(subcase), N, scale_idx));

if scale_idx >= 10 && ~(strcmpi(case_type, 'spread') && strcmpi(subcase, 'cos2') && N == 7)
    fprintf('[Worker] Scale %02d (l*=%.2e) pruned (asymptotic breakdown plateau l* > 1.0 characterized).\n', scale_idx, current_scale);
    save(saveName, 'case_type', 'subcase', 'N', 'scale_idx', 'current_scale', ...
        'waveFieldEnsemble', 'particleEnsemble', '-v7.3');
    results = struct('MIAE', NaN, 'peak_error', NaN, 'anisotropy', NaN);
    return;
end

%% 2. Spectral and Environmental Setup (Exact 64 Frequency Bins)
dTheta = 90;
f_vec  = linspace(0.04, 0.60, 64);
w_vec  = 2 * pi * f_vec;

switch lower(case_type)
    case 'spread'
        % Baseline Hs = 1.5 m, Tp = 6 s with variable spreading width
        Hm0 = 1.5;
        Tp  = 6.0;
        lambdap = (2*pi) / w2k((2*pi)/Tp);
        parametricSpectra = jonswap(w_vec, [Hm0 Tp]);
        
        switch lower(subcase)
            case 'cos2'
                % Broad wind-sea: S = 1 -> [cos(theta/2)]^2
                parametricDistribution = spreading(dTheta, 'cos2s', 0, 1, w_vec, 0);
            case 'cos6'
                % Moderate wind-sea: S = 3 -> [cos(theta/2)]^6
                parametricDistribution = spreading(dTheta, 'cos2s', 0, 3, w_vec, 0);
            case 'cos20'
                % Narrow swell: S = 10 -> [cos(theta/2)]^20
                parametricDistribution = spreading(dTheta, 'cos2s', 0, 10, w_vec, 0);
            otherwise
                error('Unknown spreading subcase: %s', subcase);
        end
        parametricDirectionalSpectrum = mkdspec(parametricSpectra, parametricDistribution);

    case 'period'
        % Variable peak period to verify period-invariance under l* = lrms / lambda_p
        Hm0 = 1.5;
        Tp  = str2double(string(subcase));
        lambdap = (2*pi) / w2k((2*pi)/Tp);
        parametricSpectra = jonswap(w_vec, [Hm0 Tp]);
        % Standard cos2 spreading
        parametricDistribution = spreading(dTheta, 'cos2s', 0, 1, w_vec, 0);
        parametricDirectionalSpectrum = mkdspec(parametricSpectra, parametricDistribution);

    case 'crossing'
        % Dual-peak crossing seas at identical peak period
        Hm0_1 = 1.2; Hm0_2 = 1.2;
        Hm0 = sqrt(Hm0_1^2 + Hm0_2^2); % Combined significant wave height
        Tp = 7.0;
        lambdap = (2*pi) / w2k((2*pi)/Tp);
        S1 = jonswap(w_vec, [Hm0_1 Tp]);
        S2 = jonswap(w_vec, [Hm0_2 Tp]);
        
        switch lower(subcase)
            case 'cross60'
                th1 = -pi/6; th2 = pi/6; % 60 deg separation
            case 'cross90'
                th1 = -pi/4; th2 = pi/4; % 90 deg separation
            otherwise
                error('Unknown crossing subcase: %s', subcase);
        end
        D1 = spreading(dTheta, 'cos2s', th1, 3, w_vec, 0);
        D2 = spreading(dTheta, 'cos2s', th2, 3, w_vec, 0);
        DS1 = mkdspec(S1, D1);
        DS2 = mkdspec(S2, D2);
        parametricDirectionalSpectrum = DS1;
        parametricDirectionalSpectrum.S = DS1.S + DS2.S;

    case 'mixed'
        % Mixed Swell + Wind-Sea (different periods and angles)
        % Swell: Tp = 12s from 0 deg (narrow)
        % Wind-sea: Tp = 5s from 75 deg (broad)
        Hm0_swell = 1.5; Tp_swell = 12.0;
        Hm0_wind  = 1.5; Tp_wind  = 5.0;
        Hm0 = sqrt(Hm0_swell^2 + Hm0_wind^2); % Combined significant wave height
        Tp = Tp_swell; % dominant period for normalization
        lambdap = (2*pi) / w2k((2*pi)/Tp);
        
        S_swell = jonswap(w_vec, [Hm0_swell Tp_swell]);
        S_wind  = jonswap(w_vec, [Hm0_wind  Tp_wind]);
        D_swell = spreading(dTheta, 'cos2s', 0, 10, w_vec, 0);
        D_wind  = spreading(dTheta, 'cos2s', 75*pi/180, 1, w_vec, 0);
        
        DS_swell = mkdspec(S_swell, D_swell);
        DS_wind  = mkdspec(S_wind,  D_wind);
        parametricDirectionalSpectrum = DS_swell;
        parametricDirectionalSpectrum.S = DS_swell.S + DS_wind.S;

    case 'bimodal'
        % Frequency-dependent bimodal spreading (Ewans style)
        Hm0 = 1.5; Tp = 6.0;
        lambdap = (2*pi) / w2k((2*pi)/Tp);
        parametricSpectra = jonswap(w_vec, [Hm0 Tp]);
        parametricDistribution = spreading(dTheta, 'bimodal', 0, [15 15 0.52 5 -2.5 0 1 inf], w_vec, 1);
        parametricDirectionalSpectrum = mkdspec(parametricSpectra, parametricDistribution);

    case 'reference'
        % Deterministic benchmark array testing against standard JONSWAP baseline
        Hm0 = 1.5; Tp = 6.0;
        lambdap = (2*pi) / w2k((2*pi)/Tp);
        parametricSpectra = jonswap(w_vec, [Hm0 Tp]);
        parametricDistribution = spreading(dTheta, 'cos2s', 0, 1, w_vec, 0);
        parametricDirectionalSpectrum = mkdspec(parametricSpectra, parametricDistribution);

    otherwise
        error('Unknown case_type: %s', case_type);
end

% Target mean-square inter-particle distance parameter
targetL2 = (lambdap * current_scale)^2;

%% 3. Array Geometry Generation
theta_bins = parametricDirectionalSpectrum.theta(:);
parametricDistribution = trapz(parametricDirectionalSpectrum.w, parametricDirectionalSpectrum.S');
anisotropy = zeros(1, particleEnsemble);

if strcmpi(case_type, 'reference')
    % Deterministic Reference Array: Rotate through angles to test directional sensitivity
    [x, y, l2] = generate_reference_array(subcase, N, particleEnsemble, targetL2);
else
    % Random Gaussian Array
    [x, y, l2] = randomParticleLocationsFromL2(N, particleEnsemble, targetL2);
end

% Calculate Co-Array Anisotropy Ratio (lambda_min / lambda_max)
for k = 1:particleEnsemble
    xk = x(:, k) - mean(x(:, k));
    yk = y(:, k) - mean(y(:, k));
    cov_mat = [mean(xk.^2), mean(xk.*yk); mean(xk.*yk), mean(yk.^2)];
    eig_vals = eig(cov_mat);
    anisotropy(k) = min(eig_vals) / max(eig_vals);
end

%% 4. Time Domain Simulation & Cross-Spectral Estimation
simDuration = samplingMinutes * 60;
Nt          = round((1/dt) * simDuration);
simTime     = (0:Nt-1)' * dt;

sampledDirectionConf       = zeros(dTheta, waveFieldEnsemble, particleEnsemble);
sampledDirectionalSpecConf = zeros(dTheta, length(f_vec), waveFieldEnsemble, particleEnsemble);

fprintf('[Worker] Running %s_%s | N=%d | Scale %02d (l*=%.2e) | %d waves x %d configs\n', ...
    case_type, string(subcase), N, scale_idx, current_scale, waveFieldEnsemble, particleEnsemble);

for ens = 1:waveFieldEnsemble
    % Generate random wave phases ONCE per wave realization
    [~, currentEnsemblePhases] = simulateSensorTimeseries(parametricDirectionalSpectrum, 0, 0, simTime(1));

    for xx = 1:particleEnsemble
        sensorLocationX = x(:, xx)';
        sensorLocationY = y(:, xx)';
        numSensors = numel(sensorLocationX);

        sensorLocationXdemean = sensorLocationX - mean(sensorLocationX);
        sensorLocationYdemean = sensorLocationY - mean(sensorLocationY);

        % Surface elevation time series
        sensorTimeSeries = simulateSensorTimeseries(parametricDirectionalSpectrum, ...
            sensorLocationXdemean, ...
            sensorLocationYdemean, ...
            simTime, ...
            currentEnsemblePhases);

        % Cross-spectral density estimation via Welch averaged periodogram in dat2dspec
        sampledData   = [simTime, sensorTimeSeries];
        sensorTypes   = repmat(sensortypeid('n'), numSensors, 1);
        positionData  = [sensorLocationXdemean', sensorLocationYdemean', zeros(numSensors, 1)];
        depth         = inf;
        bfuncs        = ones(numSensors, 1);
        positionInput = [positionData, sensorTypes, bfuncs];

        % Full 64-frequency-band estimation
        nfft = (length(f_vec) - 1) * 2;
        sampledDirectionalSpectrum = dat2dspec(sampledData, positionInput, depth, nfft, dTheta, dMethod);

        sampledDirectionalSpecConf(:, :, ens, xx) = sampledDirectionalSpectrum.S;
        sampledDirectionConf(:, ens, xx)         = trapz(sampledDirectionalSpectrum.w, sampledDirectionalSpectrum.S');
    end
end

%% 5. Metric Reduction & Data Packaging
% Frequency-resolved 2D spectrum averaged across wave field realizations
sampledEnsembleSpectrum     = squeeze(mean(sampledDirectionalSpecConf, 3));
sampledEnsembleDistribution = squeeze(mean(sampledDirectionConf, 2));
w_est                       = sampledDirectionalSpectrum.w(:);
f_est                       = w_est / (2 * pi);

% Compute Mean Integrated Absolute Error (with explicit dtheta integration weight)
dtheta_rad = theta_bins(2) - theta_bins(1);
trueDist_col = parametricDistribution(:);
true_energy = trapz(theta_bins, trueDist_col);

% Area-normalized total variation error for each configuration
MIAE = zeros(1, particleEnsemble);
peak_error_deg = zeros(1, particleEnsemble);

[~, truePeakIdx] = max(trueDist_col);
truePeakTheta = theta_bins(truePeakIdx);

for xx = 1:particleEnsemble
    estDist = sampledEnsembleDistribution(:, xx);
    est_energy = trapz(theta_bins, estDist);
    if est_energy > 0
        % Energy-normalized distributions (rad^-1)
        normEst  = estDist / est_energy;
        normTrue = trueDist_col / true_energy;
    else
        normEst  = estDist;
        normTrue = trueDist_col;
    end
    MIAE(xx) = sum(abs(normEst - normTrue)) * dtheta_rad;

    [~, estPeakIdx] = max(estDist);
    peak_error_deg(xx) = abs(atan2(sin(theta_bins(estPeakIdx) - truePeakTheta), cos(theta_bins(estPeakIdx) - truePeakTheta))) * (180/pi);
end

saveName = fullfile(out_dir, sprintf('%s_%s_N%02d_scale_%02d.mat', ...
    case_type, string(subcase), N, scale_idx));

if saveFull2D
    save(saveName, 'case_type', 'subcase', 'N', 'scale_idx', 'current_scale', 'targetL2', ...
        'lambdap', 'Tp', 'Hm0', 'f_vec', 'f_est', 'w_est', 'theta_bins', 'parametricDistribution', ...
        'parametricDirectionalSpectrum', 'sampledDirectionConf', ...
        'sampledEnsembleSpectrum', 'sampledEnsembleDistribution', ...
        'x', 'y', 'l2', 'anisotropy', 'MIAE', 'peak_error_deg', '-v7.3');
else
    save(saveName, 'case_type', 'subcase', 'N', 'scale_idx', 'current_scale', 'targetL2', ...
        'lambdap', 'Tp', 'Hm0', 'f_vec', 'f_est', 'w_est', 'theta_bins', 'parametricDistribution', ...
        'parametricDirectionalSpectrum', 'sampledDirectionConf', ...
        'sampledEnsembleDistribution', ...
        'x', 'y', 'l2', 'anisotropy', 'MIAE', 'peak_error_deg', '-v7.3');
end

fprintf('[Worker] Finished and saved: %s\n', saveName);
results = struct('MIAE', MIAE, 'peak_error', peak_error_deg, 'anisotropy', anisotropy);
end

%% Helper: Generate Deterministic Reference Arrays
function [x, y, l2] = generate_reference_array(geom_type, N, numConfigs, targetL2)
    % Generates canonical geometric reference arrays scaled to targetL2
    % Rotates array by delta_theta to test directional isotropy vs. random arrays
    rot_angles = linspace(0, pi/2, numConfigs);
    x = zeros(N, numConfigs);
    y = zeros(N, numConfigs);
    l2 = zeros(1, numConfigs);
    
    switch lower(geom_type)
        case 'regular_polygon'
            % Regular N-gon on a circle
            theta_poly = linspace(0, 2*pi, N+1);
            theta_poly = theta_poly(1:N);
            x0 = cos(theta_poly)';
            y0 = sin(theta_poly)';
            
        case 'centered_circle'
            % 1 sensor at origin, N-1 sensors on regular polygon perimeter
            theta_poly = linspace(0, 2*pi, N);
            theta_poly = theta_poly(1:N-1);
            x0 = [0; cos(theta_poly)'];
            y0 = [0; sin(theta_poly)'];
            
        case 'linear'
            % Collinear array (degenerate baseline)
            x0 = linspace(-1, 1, N)';
            y0 = zeros(N, 1);
            
        otherwise
            error('Unknown reference geometry: %s', geom_type);
    end
    
    % Compute baseline l2 of unit template
    mean_sq_dist = 0;
    count = 0;
    for i = 1:N-1
        for j = i+1:N
            mean_sq_dist = mean_sq_dist + (x0(i)-x0(j))^2 + (y0(i)-y0(j))^2;
            count = count + 1;
        end
    end
    mean_sq_dist = mean_sq_dist / count;
    
    % Scale template to match targetL2
    scale_factor = sqrt(targetL2 / mean_sq_dist);
    x0 = x0 * scale_factor;
    y0 = y0 * scale_factor;
    
    % Rotate array for each configuration to test incident wave angle sensitivity
    for k = 1:numConfigs
        ang = rot_angles(k);
        R_mat = [cos(ang), -sin(ang); sin(ang), cos(ang)];
        coords = R_mat * [x0'; y0'];
        x(:, k) = coords(1, :)';
        y(:, k) = coords(2, :)';
        l2(k) = targetL2;
    end
end
