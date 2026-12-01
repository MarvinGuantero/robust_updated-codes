
function [cov_nmse, bp_nmse, P_actual, P_desired] = ...
    compute_sensing_metrics(X, Rd, theta_deg)
% COMPUTE_SENSING_METRICS
%
% Evaluates transmit-side sensing performance for RIS-ISAC.
%
% INPUTS:
%   X         - Optimized transmit waveform [N x M]
%   Rd        - Desired transmit covariance [N x N]
%   theta_deg - Angular evaluation grid in degrees
%
% OUTPUTS:
%   cov_nmse  - Normalized covariance matching error
%   bp_nmse   - Normalized beampattern matching error
%   P_actual  - Actual transmit beampattern
%   P_desired - Desired transmit beampattern
%
% Corresponding manuscript equations:
%   S1 - Empirical transmit covariance
%   S2 - Covariance NMSE
%   S3 - ULA steering vector
%   S4 - Actual transmit beampattern
%   S5 - Desired transmit beampattern
%   S6 - Beampattern NMSE

%% Step 1: Validate inputs

[N, M] = size(X);

assert(isequal(size(Rd), [N, N]), ...
    'Rd must be an N-by-N covariance matrix.');

assert(all(isfinite(X(:))), ...
    'X contains non-finite values.');

assert(all(isfinite(Rd(:))), ...
    'Rd contains non-finite values.');

assert(~isempty(theta_deg), ...
    'Angular evaluation grid cannot be empty.');

%% Step 2: Empirical transmit covariance (S1)

Rx = (X * X') / M;

% Enforce Hermitian symmetry numerically
Rx = (Rx + Rx') / 2;
Rd = (Rd + Rd') / 2;

%% Step 3: Normalized covariance error (S2)

den_cov = norm(Rd, 'fro')^2;

assert(den_cov > 0, ...
    'Desired covariance must have nonzero norm.');

cov_nmse = norm(Rx - Rd, 'fro')^2 / den_cov;

%% Step 4: Initialize beampattern arrays

Q = numel(theta_deg);

P_actual = zeros(1, Q);
P_desired = zeros(1, Q);

antenna_index = (0:N-1).';

%% Step 5: Evaluate beampattern (S3-S5)

for q = 1:Q

    phi = theta_deg(q);

    % Normalized ULA steering vector
    % Half-wavelength antenna spacing
    a = exp(1j*pi*antenna_index*sind(phi)) ...
        / sqrt(N);

    % Actual transmit beampattern
    P_actual(q) = real(a' * Rx * a);

    % Desired transmit beampattern
    P_desired(q) = real(a' * Rd * a);

end

%% Step 6: Normalized beampattern error (S6)

den_bp = sum(abs(P_desired).^2);

assert(den_bp > 0, ...
    'Desired beampattern has zero total squared power.');

bp_nmse = sum( ...
    abs(P_actual - P_desired).^2 ...
    ) / den_bp;

%% Step 7: Final validation

assert(isfinite(cov_nmse) && cov_nmse >= 0, ...
    'Invalid covariance NMSE.');

assert(isfinite(bp_nmse) && bp_nmse >= 0, ...
    'Invalid beampattern NMSE.');

end
