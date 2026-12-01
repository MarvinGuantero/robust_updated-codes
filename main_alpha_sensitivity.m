%% Alpha Sensitivity Analysis for Scenario-Based Robust RIS-ISAC Design
% Sensitivity analysis requested for perturbation scaling parameter alpha

close all;
clear all;
clc;

%% ========================================================================
%  SIMULATION PARAMETERS
%  ========================================================================

% Reproducibility
rng(2026);

% System Parameters
N = 20;         % Number of antennas at base station
K = 4;          % Number of communication users
M = 30;         % Number of symbols
L = 16;         % Number of RIS elements

% Power Settings
P0_dbm = 20;
P0 = 10^(P0_dbm/10) / 1e3;

% Radar-communication trade-off parameter
rho = 0.2;

% Algorithm Parameters
max_iteration = 100;
convergence_threshold = 0.01;
Num_iter = 50;

% Load desired radar pattern
load Rd.mat;
F = chol(Rd);

%% ========================================================================
%  ALPHA SENSITIVITY PARAMETERS
%  ========================================================================

% Values of alpha to evaluate
alpha_set = [0.7, 0.8, 0.9, 1.0];

% Representative CSI error levels
epsilon_alpha_set = [0.10, 0.20];

% Representative SNR
SNR_dB_alpha = 10;
SNR_alpha = 10^(SNR_dB_alpha/10);
N0_alpha = 1 / SNR_alpha;

% Store individual Monte Carlo results
alpha_rate = zeros(length(alpha_set), ...
                   length(epsilon_alpha_set), ...
                   Num_iter);

fprintf('\n=======================================================\n');
fprintf('Starting Alpha Sensitivity Analysis\n');
fprintf('=======================================================\n');
fprintf('SNR = %d dB\n', SNR_dB_alpha);
fprintf('Monte Carlo iterations = %d\n\n', Num_iter);

%% ========================================================================
%  MONTE CARLO SIMULATION
%  ========================================================================

for eps_idx = 1:length(epsilon_alpha_set)

    epsilon = epsilon_alpha_set(eps_idx);

    for mc_iter = 1:Num_iter

        % Generate symbols ONCE for all alpha values
        S = randi(2, K, M) * 2 - 3;

        % Generate true channels ONCE for all alpha values
        [H_bu_true, H_br_true, H_ru_true] = ...
            generate_channels(N, K, L);

        % Generate estimated channels ONCE for all alpha values
        [H_bu_est, H_br_est, H_ru_est] = ...
            generate_channels_with_error( ...
            H_bu_true, H_br_true, H_ru_true, epsilon);

        % Evaluate all alpha values using the SAME channel realization
        for alpha_idx = 1:length(alpha_set)

            alpha = alpha_set(alpha_idx);

            % Scenario-based robust design
            [X_robust, THETA_robust] = ...
                robust_waveform_design( ...
                H_bu_est, H_br_est, H_ru_est, ...
                S, F, M, P0, rho, N0_alpha, L, ...
                max_iteration, convergence_threshold, ...
                epsilon, alpha);

            % Evaluate on true channels
            H_robust = ...
                H_bu_true + ...
                H_ru_true * THETA_robust * H_br_true;

            alpha_rate(alpha_idx, eps_idx, mc_iter) = ...
                compute_sum_rate( ...
                H_robust, X_robust, S, N0_alpha, K);
        end

        if mod(mc_iter, 10) == 0 || mc_iter == 1
            fprintf('epsilon = %.2f: %d/%d iterations completed\n', ...
                epsilon, mc_iter, Num_iter);
        end
    end
end

%% ========================================================================
%  COMPUTE AVERAGE RESULTS
%  ========================================================================

alpha_results = mean(alpha_rate, 3);
alpha_std = std(alpha_rate, 0, 3);

fprintf('\n=======================================================\n');
fprintf('ALPHA SENSITIVITY RESULTS\n');
fprintf('SNR = %d dB\n', SNR_dB_alpha);
fprintf('=======================================================\n\n');

fprintf('%-10s %-18s %-18s\n', ...
    'Alpha', 'epsilon = 0.10', 'epsilon = 0.20');

fprintf('--------------------------------------------------\n');

for alpha_idx = 1:length(alpha_set)
    fprintf('%-10.1f %-18.4f %-18.4f\n', ...
        alpha_set(alpha_idx), ...
        alpha_results(alpha_idx, 1), ...
        alpha_results(alpha_idx, 2));
end

%% ========================================================================
%  PLOT RESULTS
%  ========================================================================

figure;
hold on;
grid on;
box on;

for eps_idx = 1:length(epsilon_alpha_set)

    plot(alpha_set, alpha_results(:, eps_idx), ...
        '-o', ...
        'LineWidth', 2, ...
        'MarkerSize', 8, ...
        'DisplayName', ...
        sprintf('\\epsilon = %.2f', ...
        epsilon_alpha_set(eps_idx)));
end

xlabel('Perturbation Scaling Parameter \alpha');
ylabel('Sum Rate (bits/s/Hz)');
title(sprintf('Sensitivity to \\alpha at SNR = %d dB', ...
    SNR_dB_alpha));

legend('Location', 'best');

%% ========================================================================
%  SAVE RESULTS
%  ========================================================================

save('results_alpha_sensitivity.mat', ...
    'alpha_set', ...
    'epsilon_alpha_set', ...
    'alpha_results', ...
    'alpha_std', ...
    'alpha_rate', ...
    'SNR_dB_alpha', ...
    'Num_iter');

saveas(gcf, 'alpha_sensitivity.png');
saveas(gcf, 'alpha_sensitivity.fig');

fprintf('\n=======================================================\n');
fprintf('Alpha Sensitivity Analysis Completed\n');
fprintf('=======================================================\n');
fprintf('Results saved to results_alpha_sensitivity.mat\n');
fprintf('Figure saved to alpha_sensitivity.png\n');


%% ========================================================================
%  DISPLAY ALPHA SENSITIVITY TABLE
%  ========================================================================

SensitivityTable = table( ...
    alpha_set(:), ...
    alpha_results(:,1), ...
    alpha_results(:,2), ...
    'VariableNames', { ...
    'Alpha', ...
    'SumRate_Epsilon_010', ...
    'SumRate_Epsilon_020'});

disp(SensitivityTable);