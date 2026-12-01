
function sum_rate = compute_sum_rate(H, X, S, N0, K)

% SINR-based Gaussian-equivalent spectral efficiency.
% This is not exact BPSK mutual information.

[K_s, M] = size(S);

assert(K_s == K);
assert(size(H,1) == K);
assert(size(H,2) == size(X,1));
assert(size(X,2) == M);
assert(N0 > 0);

% Equivalent communication precoder
W = X * pinv(S);

% Residual waveform
E = X - W*S;

% Symbol power
Ps = mean(abs(S).^2, 2);

rate = zeros(K,1);

for k = 1:K

    hk = H(k,:);

    gains = abs(hk*W).^2;

    % Desired communication power
    desired = gains(k)*Ps(k);

    % Multiuser interference
    interference = sum(gains.*Ps.') - desired;

    % Residual waveform contribution
    residual = mean(abs(hk*E).^2);

    % Revised SINR
    SINR = desired / ...
        (max(real(interference),0) ...
        + max(real(residual),0) + N0);

    rate(k) = log2(1 + SINR);

end

sum_rate = sum(rate);

end
