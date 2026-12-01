
%% rho_sensitivity.m
% Reviewer 1 Minor 8 / Reviewer 2 Comment 4
% Communication-transmit-beampattern trade-off

clearvars;
close all;
clc;

rng(2026,'twister');

%% Simulation parameters
N = 20;
K = 4;
M = 30;
L = 16;

P0_dbm = 20;
P0 = 10^(P0_dbm/10)/1e3;

SNR_dB = 10;

% IMPORTANT:
% Replace with the final verified noise normalization
% used in the revised main simulation.
N0 = 1/10^(SNR_dB/10);

epsilon = 0.20;

% CSI scenario scaling parameter
% Keep alpha fixed throughout the rho sensitivity experiment
alpha = 0.8;

rho_set = [0.1 0.2 0.4 0.6 0.8 0.9];

Num_iter = 50;

max_iteration = 100;
convergence_threshold = 0.01;

theta_grid = -90:1:90;

%% Load desired covariance
load Rd.mat;

Rd = (Rd+Rd')/2;

[V,D] = eig(Rd);
lambda = real(diag(D));

assert(min(lambda) >= -1e-9, ...
    'Rd must be positive semidefinite.');

F = V*diag(sqrt(max(lambda,0)));

fprintf('trace(Rd) = %.6f\n',real(trace(Rd)));
fprintf('P0 = %.6f\n',P0);

%% Result storage
n_rho = numel(rho_set);

rate_results = zeros(n_rho,Num_iter);
cov_results = zeros(n_rho,Num_iter);
bp_results = zeros(n_rho,Num_iter);

%% Monte Carlo simulation
for mc = 1:Num_iter

    % Same transmitted symbols for every rho
    S = randi(2,K,M)*2-3;

    % Same true channels for every rho
    [H_bu_true,H_br_true,H_ru_true] = ...
        generate_channels(N,K,L);

    % Same estimated channels for every rho
    [H_bu_est,H_br_est,H_ru_est] = ...
        generate_channels_with_error( ...
        H_bu_true,H_br_true,H_ru_true,epsilon);

    for r = 1:n_rho

        rho = rho_set(r);

        % Fix the internal random scenario stream
        % across rho values for this trial.
        outer_state = rng;
        rng(100000+mc,'twister');

        [X, THETA] = robust_waveform_design( ...
            H_bu_est, H_br_est, H_ru_est, ...
            S, F, M, P0, rho, N0, L, ...
            max_iteration, ...
            convergence_threshold, epsilon, alpha);

        rng(outer_state);

        %% Evaluate on the true communication channel
        H_true = H_bu_true + ...
            H_ru_true*THETA*H_br_true;

        % Use the revised communication metric
        rate_results(r,mc) = ...
            compute_sum_rate(H_true,X,S,N0,K);

        %% Transmit-side sensing evaluation
        [cov_nmse,bp_nmse] = ...
            compute_sensing_metrics( ...
            X,Rd,theta_grid);

        cov_results(r,mc) = cov_nmse;
        bp_results(r,mc) = bp_nmse;

    end

    if mod(mc,5)==0
        fprintf('Completed %d/%d trials\n', ...
            mc,Num_iter);
    end

end

%% Average results
rate_avg = mean(rate_results,2);
cov_avg = mean(cov_results,2);
bp_avg = mean(bp_results,2);

%% Create results table
TableIV = table( ...
    rho_set(:), ...
    rate_avg, ...
    cov_avg, ...
    bp_avg, ...
    'VariableNames', ...
    {'rho','CommunicationMetric', ...
     'CovarianceNMSE','BeampatternNMSE'});

disp(TableIV);

writetable(TableIV, ...
    'TableIV_rho_sensitivity.csv');

writetable(TableIV, ...
    'TableIV_rho_sensitivity.xlsx');

%% Figure: communication versus beampattern NMSE
figure('Color','w');

plot(bp_avg,rate_avg,'-o', ...
    'LineWidth',2,'MarkerSize',8);

hold on;
grid on;
box on;

for r = 1:n_rho

    text(bp_avg(r),rate_avg(r), ...
        sprintf('  rho=%.1f',rho_set(r)));

end

xlabel('Normalized Transmit-Beampattern Error');
ylabel('Gaussian-Equivalent Sum Spectral Efficiency');

title('Communication-Transmit-Beampattern Trade-off');

exportgraphics(gcf, ...
    'Fig4_rho_tradeoff.png', ...
    'Resolution',300);

%% Figure: metrics versus rho
figure('Color','w');

tiledlayout(1,2);

nexttile;

plot(rho_set,rate_avg,'-o','LineWidth',2);
grid on;
xlabel('Trade-off Parameter \rho');
ylabel('Gaussian-Equivalent Sum Spectral Efficiency');

nexttile;

plot(rho_set,bp_avg,'-s','LineWidth',2);
grid on;
xlabel('Trade-off Parameter \rho');
ylabel('Normalized Beampattern Matching Error');

exportgraphics(gcf, ...
    'Fig4_rho_sensitivity.png', ...
    'Resolution',300);

%% Save raw results
save('rho_sensitivity_results.mat', ...
    'rho_set','rate_results', ...
    'cov_results','bp_results', ...
    'rate_avg','cov_avg','bp_avg', ...
    'epsilon','SNR_dB','Num_iter');

fprintf('\nRho sensitivity analysis completed.\n');
