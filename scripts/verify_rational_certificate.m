%% verify_rational_certificate.m
% Standalone exact rational Banach contraction certificate (MATLAB Symbolic Math Toolbox).
%
% Verifies the polynomial equation P(X) = det(X)^3 F(X) for the two-term
% rational example (q1, q2) = (1, 3) in Section 6.2 of the main article and
% Section SM1 of the supplementary materials.
%
% Run from the repository root:
%   matlab -batch "run('scripts/verify_rational_certificate.m')"

fprintf('=== Exact Rational Banach Contraction Certificate (MATLAB sym) ===\n');

A1 = [sym(2561)/100, sym(16)/5; sym(16)/5, sym(41)/100];
A2 = [sym(1310727)/700, sym(128)/35; sym(128)/35, sym(3)/175];
Q  = [sym('2153148379087')/sym('128450560000'), -sym('26907547')/sym('10035200'); ...
      -sym('26907547')/sym('10035200'), sym('164531')/sym('245000')];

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

fprintf('\nALL EXACT RATIONAL CERTIFICATE CHECKS PASSED (MATLAB sym).\n');
