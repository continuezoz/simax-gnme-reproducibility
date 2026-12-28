%% verify_QeqI_multiplicity.m
% Verifies the exact rank-1 asymptotic formula for fixed Q = I_2:
%   0 < q_1 < 1 < q_2,  D = diag(lam1, lam2),  lam2 > 1 fixed, lam1 -> inf,
%   u1 = [c*sqrt(d1); s*sqrt(d2)], u2 = [-s*sqrt(d1); c*sqrt(d2)],
%   d_i = 1 - 1/lam_i, c^2 + s^2 = 1.
%
% As lam1 -> inf (fixed lam2 > 1, c in (0,1)):
%   N(D) -> [ q1*c^2,           q1*s^2;
%             s^2*(q2*d2 - 2),  q2*c^2*d2 + 2*s^2 ]
% and as c -> 0^+:
%   N(D) -> [ 0,         q1;
%             q2*d2 - 2, 2  ],   det(I_2 + N(D)) -> 3 - q1*(q2*d2 - 2).
%
% All computations are log-scaled to avoid floating-point underflow.
%
% Run from the repository root:
%   matlab -batch "run('scripts/verify_QeqI_multiplicity.m')"

fprintf('=== Verification 2: Q = I_2 Rank-1 Asymptotics & Multiplicity ===\n');

%% Part A: Convergence to exact analytical limit for fixed (lam2, c)
fprintf('\n--- Part A: Convergence to fixed-(lam2, c) limit as lam1 -> inf ---\n');
fprintf('%10s %6s %7s %12s %12s %12s %12s\n', ...
    '(q1,q2)', 'lam2', 'c', 'lam1', 'det(I+N)', 'det_lim', '|err|');

cases = [
    0.5,  9.0, 10.0, 0.05;
    0.5, 10.0, 20.0, 0.05;
    0.5, 12.0, 20.0, 0.05;
    0.8,  6.0, 50.0, 0.02;
    0.9,  6.0, 25.0, 0.02;
];

for ic = 1:size(cases, 1)
    q1 = cases(ic, 1); q2 = cases(ic, 2);
    lam2 = cases(ic, 3); c = cases(ic, 4); s = sqrt(1 - c^2);
    d2 = 1 - 1 / lam2;

    N_lim = [q1 * c^2,              q1 * s^2;
             s^2 * (q2 * d2 - 2),   q2 * c^2 * d2 + 2 * s^2];
    det_lim = (1 + N_lim(1,1)) * (1 + N_lim(2,2)) - N_lim(1,2) * N_lim(2,1);
    det_c0  = 3 - q1 * (q2 * d2 - 2);

    assert(det_c0 < 0, sprintf('Expected 3 - q1*(q2*d2-2) < 0, got %.6f', det_c0));
    assert(det_lim < 0, sprintf('Expected det_lim < 0, got %.6f', det_lim));

    errs = zeros(1, 4);
    % Scale lam1 so (lam1/lam2)^{-(1-q1)/2} spans 10^{-1} .. 10^{-4} (log-scaled, no underflow)
    lam1_list = lam2 * 10.^((2.0 / (1 - q1)) * [1, 2, 3, 4]);
    for il = 1:length(lam1_list)
        lam1 = lam1_list(il);
        d1 = 1 - 1 / lam1;
        r = lam1 / lam2;
        log_r = log(r);

        % Log-scaled unit vectors u1, u2
        u1 = [c * sqrt(d1); s * sqrt(d2)];
        u2 = [-s * sqrt(d1); c * sqrt(d2)];

        % Stable z1: proportional to [u1(1); r^(-(1-q1)/2) * u1(2)] (since q1 < 1)
        scale1 = exp(-0.5 * (1 - q1) * log_r);
        z1_raw = [u1(1); scale1 * u1(2)];
        z1 = z1_raw / norm(z1_raw);

        % Stable z2: proportional to [r^(-(q2-1)/2) * u2(1); u2(2)] (since q2 > 1)
        scale2 = exp(-0.5 * (q2 - 1) * log_r);
        z2_raw = [scale2 * u2(1); u2(2)];
        z2 = z2_raw / norm(z2_raw);

        % Stable products w_i * (z_i)_1 * (z_i)_2 (avoid Inf * 0 overflow!)
        % w_i = exp((q_i - 1) * t) * (1 - exp(-2*q_i*t)) / (1 - exp(-2*t)), t = 0.5*log_r
        % For q1 < 1: w1 * z1(2) = (1 - r^{-q1})/(1 - r^{-1}) * u1(2) / norm(z1_raw)
        % For q2 > 1: w2 * z2(1) = (1 - r^{-q2})/(1 - r^{-1}) * u2(1) / norm(z2_raw)
        fac1 = (1 - exp(-q1 * log_r)) / (1 - exp(-log_r));
        fac2 = (1 - exp(-q2 * log_r)) / (1 - exp(-log_r));
        w1_z12 = fac1 * (scale1^2) * z1(1) * u1(2) / norm(z1_raw);
        w2_z21 = fac2 * z2(2) * u2(1) / norm(z2_raw);

        us = {u1, u2}; zs = {z1, z2}; qs = [q1, q2]; wprod = [w1_z12, w2_z21];
        N = zeros(2);
        for i = 1:2
            for j = 1:2
                p1 = zs{i}(1) * us{j}(1);
                p2 = zs{i}(2) * us{j}(2);
                N(i, j) = qs(i) * (p1^2 + p2^2) + 2 * wprod(i) * us{j}(1) * us{j}(2);
            end
        end

        dt = (1 + N(1,1)) * (1 + N(2,2)) - N(1,2) * N(2,1);
        err = abs(dt - det_lim);
        errs(il) = err;
        fprintf('(%3.1f,%4.1f) %6.1f %7.2f %12.1e %12.6f %12.6f %12.3e\n', ...
            q1, q2, lam2, c, lam1, dt, det_lim, err);
    end
    assert(errs(end) < errs(1) && errs(end) < 1e-2, ...
        sprintf('Did not converge to det_lim for (%.1f, %.1f): errs=[%.2e, %.2e, %.2e]', ...
        q1, q2, errs(1), errs(2), errs(3)));
end

%% Part B: Check c -> 0^+, lam2 -> inf limit 3 - q1*(q2 - 2)
fprintf('\n--- Part B: Check limit 3 - q1*(q2 - 2) as c -> 0, lam2 -> inf ---\n');
for ic = 1:size(cases, 1)
    q1 = cases(ic, 1); q2 = cases(ic, 2);
    lim_inf = 3 - q1 * (q2 - 2);
    lam2 = 1e4; c = 1e-3; s = sqrt(1 - c^2); d2 = 1 - 1/lam2;
    N_lim = [q1 * c^2, q1 * s^2; s^2 * (q2 * d2 - 2), q2 * c^2 * d2 + 2 * s^2];
    det_lim = (1 + N_lim(1,1)) * (1 + N_lim(2,2)) - N_lim(1,2) * N_lim(2,1);
    assert(lim_inf < 0 && abs(det_lim - lim_inf) < 1e-2, ...
        sprintf('Limit mismatch for (%.1f, %.1f): %.6f vs %.6f', q1, q2, det_lim, lim_inf));
    fprintf('(%3.1f,%4.1f): 3 - q1*(q2-2) = %+.4f, N_lim(lam2=1e4,c=1e-3) det = %+.6f\n', ...
        q1, q2, lim_inf, det_lim);
end

%% Part C: Reference check for m = 3, Q = I_2, qs = (1, 3, 0.2)
fprintf('\n--- Part C: Reference check for m = 3, Q = I_2, qs = (1, 3, 0.2) ---\n');
qs3 = [1.0, 3.0, 0.2];
lam1 = 5000; lam2 = 2.0;
d1 = 1 - 1/lam1; d2 = 1 - 1/lam2;
r = lam1 / lam2; t = 0.5 * log(r);
e1 = max(1, qs3(1)); e2 = qs3(2);
v1 = [lam1^(e1/2); lam2^(e1/2)];
v2 = [lam1^(e2/2); lam2^(e2/2)];
u1 = [lam1^(-1/2)*v1(1); lam2^(-1/2)*v1(2)]; u1 = u1 / norm(u1);
u2 = [lam1^(-1/2)*v2(1); lam2^(-1/2)*v2(2)]; u2 = u2 / norm(u2);
s1 = 0.3; s2 = 0.3;
C1 = s1 * (u1 * u1'); C2 = s2 * (u2 * u2');
C3 = diag([d1, d2]) - C1 - C2;
assert(min(eig(C3)) > 1e-6, 'C3 must be strictly SPD');
Cs3 = {C1, C2, C3}; Bs3 = cell(3, 1);
for k = 1:3
    qk = qs3(k); Ck = Cs3{k};
    sc1 = r^(-(qk - 1)/2);
    ma = sc1^2 * Ck(1,1); mb = sc1 * Ck(1,2); mc = Ck(2,2);
    detM = max(sc1^2 * (Ck(1,1)*Ck(2,2) - Ck(1,2)^2), 0);
    sqDet = sqrt(detM);
    denom = sqrt(ma + mc + 2 * sqDet);
    sa = (ma + sqDet) / denom; sb = mb / denom; sc = (mc + sqDet) / denom;
    Bs3{k} = [sa sb; sb sc] * diag([1/sc1, 1]);
end
E = {[1 0; 0 0], [0 0; 0 1], [0 1; 1 0] / sqrt(2)};
T = eye(3);
for j = 1:3
    H = E{j};
    Y = zeros(2);
    for k = 1:3
        wk = sinh(qs3(k) * t) / sinh(t);
        Wk = [qs3(k) wk; wk qs3(k)];
        Y = Y + Bs3{k}' * (Wk .* H) * Bs3{k};
    end
    T(:, j) = T(:, j) + [Y(1,1); Y(2,2); sqrt(2) * Y(1,2)];
end
dt3 = det(T);
fprintf('m=3, Q=I_2, qs=(1,3,0.2), lam=(5000,2): det(DF(D)) = %+.6f, min_eig(C3) = %.4e\n', ...
    dt3, min(eig(C3)));
assert(dt3 < -1.0, sprintf('Expected negative det for m=3 case, got %.6f', dt3));

fprintf('\nALL Q=I_2 MULTIPLICITY ASYMPTOTIC ASSERTIONS PASSED.\n');
