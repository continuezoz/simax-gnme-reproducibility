%% verify_rational_certificate.m
% Standalone exact rational Banach contraction certificate (MATLAB Symbolic Math Toolbox).
%
% Verifies the polynomial equation P(X) = det(X)^3 F(X) for the two-term
% rational example (q1, q2) = (1, 3) in Section 6.2 of the main article and
% Section SM1 of the supplementary materials.
%
% Run from the repository root (or simax/):
%   matlab -batch "run('scripts/verify_rational_certificate.m')"

fprintf('=== Exact Rational Banach Contraction Certificate (MATLAB sym) ===\n');

A1 = [sym(2561)/100, sym(16)/5; sym(16)/5, sym(41)/100];
A2 = [sym(1310727)/700, sym(128)/35; sym(128)/35, sym(3)/175];
Q  = [sym('2153148379087')/sym('128450560000'), -sym('26907547')/sym('10035200'); ...
      -sym('26907547')/sym('10035200'), sym('164531')/sym('245000')];

% Verify exact construction A_i = beta_i R_i + delta I_2 and Q = D - sum A_i D^{-q_i} A_i.
lam_ex = sym(64);
q1_ex = sym(1); q2_ex = sym(3);
D_ex = diag([lam_ex, sym(1)]);
e1_ex = max(sym(1), q1_ex); e2_ex = q2_ex;
beta1 = sym(2)/5; beta2 = sym(1)/140; delta_ex = sym(1)/100;
v1_ex = [lam_ex^(e1_ex/2); sym(1)];
v2_ex = [lam_ex^(e2_ex/2); sym(1)];
R1_ex = v1_ex * v1_ex.';
R2_ex = v2_ex * v2_ex.';
assert(isequal(A1, beta1 * R1_ex + delta_ex * eye(2)), 'A1 construction mismatch');
assert(isequal(A2, beta2 * R2_ex + delta_ex * eye(2)), 'A2 construction mismatch');
assert(isequal(Q, D_ex - A1 * (D_ex^(-q1_ex)) * A1 - A2 * (D_ex^(-q2_ex)) * A2), ...
    'Q construction mismatch');
fprintf('Exact rank-one construction A_i = beta_i R_i + delta I_2 and Q verified.\n');

% Sylvester criterion confirms A1, A2, Q are strictly SPD.
mats = {A1, A2, Q};
names = {'A1', 'A2', 'Q'};
for k = 1:3
    M = mats{k};
    assert(isAlways(M(1,1) > 0) && isAlways(det(M) > 0), sprintf('%s is not SPD', names{k}));
end
fprintf('Sylvester SPD check passed for A1, A2, Q.\n');

syms a b c h1 h2 h3
X = [a, b; b, c];
detX = a*c - b^2;
adjX = [c, -b; -b, a];
polyM = expand(detX^3 * (X - Q) - detX^2 * A1 * adjX * A1 - A2 * adjX^3 * A2);
P = [polyM(1,1); polyM(1,2); polyM(2,2)];
DP = jacobian(P, [a, b, c]);

% Verify exact solution X1 = diag(64, 1) and exact rational det DF(X1).
P_X1 = subs(P, [a, b, c], [sym(64), sym(0), sym(1)]);
assert(all(isequal(P_X1, sym(zeros(3, 1)))), 'P(X1) != 0');
det_DF_X1 = det(subs(DP, [a, b, c], [sym(64), sym(0), sym(1)]) / sym(64)^3);
expected_det = -sym('259014715242257304928567351') / sym('377132488327168000000000000');
assert(isequal(det_DF_X1, expected_det) && isAlways(det_DF_X1 < 0), 'det DF(X1) mismatch');
fprintf('X1 = diag(64, 1) verified; det DF(X1) = %s\n', char(det_DF_X1));

% Verify disjoint SPD boxes and outward-rounded Banach contraction bounds.
r = sym(1) / sym(10^6);
labels = {'B2', 'B3'};
coords = [
    114315556, -271041,  946327;
     58871864,   51973, 1009915;
];
assert(isAlways(sym(coords(2,1))*r + r < 64 && 64 < sym(coords(1,1))*r - r), ...
    'Boxes not disjoint or fail to exclude X1');

fprintf('\n%-4s %16s %14s %14s %19s %17s\n', ...
    'Box', 'Delta_j (lower)', 'eps_j (upper)', 'k_hat (upper)', 'eps/r+k_hat (upper)', 'err_bound (upper)');
for jb = 1:2
    x0 = sym(coords(jb, :)) * r;
    a0 = x0(1); b0 = x0(2); c0 = x0(3);
    delta_min = (a0 - r)*(c0 - r) - (abs(b0) + r)^2;
    assert(isAlways(a0 - r > 0) && isAlways(c0 - r > 0) && isAlways(delta_min > 0), 'Box not SPD');

    invDP = inv(subs(DP, [a, b, c], x0));
    resid = invDP * subs(P, [a, b, c], x0);
    eps_j = max(abs(resid));

    DP_shift = subs(DP, [a, b, c], x0 + [h1, h2, h3]);
    K = eye(3) - invDP * DP_shift;

    k_hat = sym(0);
    for row = 1:3
        row_sum = sym(0);
        for col = 1:3
            expr = expand(K(row, col));
            if isequal(expr, sym(0))
                eb = sym(0);
            else
                [cf, trms] = coeffs(expr, [h1, h2, h3]);
                eb = sum(abs(cf) .* subs(trms, [h1, h2, h3], [r, r, r]));
            end
            row_sum = row_sum + eb;
        end
        if isAlways(row_sum > k_hat)
            k_hat = row_sum;
        end
    end

    ratio = eps_j / r + k_hat;
    err_bound = eps_j / (1 - k_hat);
    assert(isAlways(k_hat < 1) && isAlways(ratio < 1), 'Contraction failed');

    % Outward rounding by exact integer arithmetic.
    delta_lo = double(floor(delta_min * sym(10^6))) / 1e6;
    eps_hi   = double(ceil(eps_j * sym(10^10))) / 1e10;
    k_hi     = double(ceil(k_hat * sym(10^6))) / 1e6;
    ratio_hi = double(ceil(ratio * sym(10^4))) / 1e4;
    err_hi   = double(ceil(err_bound * sym(10^9))) / 1e9;

    fprintf('%-4s %16.6f %14.4e %14.6f %19.4f %17.3e\n', ...
        labels{jb}, delta_lo, eps_hi, k_hi, ratio_hi, err_hi);
end

fprintf('\n50-digit vpa verification of det DF(X_2) and det DF(X_3):\n');
verify_box_determinants(P, DP, [a, b, c], coords, r);

fprintf('\nALL EXACT RATIONAL CERTIFICATE CHECKS PASSED (MATLAB sym).\n');

function verify_box_determinants(P, DP, vars, coords, r)
    old_d = digits(50);
    cleanup_obj = onCleanup(@() digits(old_d)); %#ok<NASGU>
    expected_dets = [vpa('1.286499'), vpa('0.976913')];
    labels = {'X2', 'X3'};
    for jb = 1:2
        xv = reshape(vpa(sym(coords(jb, :)) * r), 1, 3);
        for it = 1:15
            pv = subs(P, vars, xv);
            if max(abs(pv)) < vpa('1e-45')
                break;
            end
            J = subs(DP, vars, xv);
            xv = xv - (J \ pv).';
        end
        pv = subs(P, vars, xv);
        assert(max(abs(pv)) < vpa('1e-40'), sprintf('50-digit Newton failed for %s', labels{jb}));
        detX = xv(1)*xv(3) - xv(2)^2;
        det_DF = det(subs(DP, vars, xv) / detX^3);
        assert(abs(det_DF - expected_dets(jb)) < vpa('1e-6'), ...
            sprintf('det DF(%s) mismatch: %s', labels{jb}, char(vpa(det_DF, 12))));
        fprintf('  %s: det DF(%s) = %s (matches %.6f)\n', ...
            labels{jb}, labels{jb}, char(vpa(det_DF, 10)), double(expected_dets(jb)));
    end
end
