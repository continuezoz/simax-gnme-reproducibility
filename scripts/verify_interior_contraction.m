%% verify_interior_contraction.m
% Verifies the strict-interior, dimension-free, kappa(Q)-free Q-linear
% contraction constant eta(q, theta) < 1 for the single-term equation
%   X - A^* X^{-q} A = Q,   q > 1,   ||A||_2^2 <= theta * gamma * mu^{q+1},
% where gamma = c_*(q)^2 = q^q / (q-1)^{q+1}, mu = lambda_min(Q), theta in (0,1).
%
% Run from the repository root:
%   matlab -batch "run('scripts/verify_interior_contraction.m')"

fprintf('=== Verification 1: Interior Contraction eta(q, theta) ===\n');
rng(20261227, 'twister');

qs = [1.5, 2.0, 3.0, 5.0];
thetas = [0.10, 0.25, 0.50, 0.80, 0.90, 0.99];

fprintf('\n--- Table A: 1D uniform contraction factor eta(q, theta) ---\n');
fprintf('%6s %7s %12s %12s %12s %12s\n', 'q', 'theta', 'eta(q,th)', 'psi(x_*)', 'x_argmax', '1-eta');
eta_table = zeros(length(qs), length(thetas));

for iq = 1:length(qs)
    q = qs(iq);
    gamma = q^q / (q - 1)^(q + 1);
    sigma = (q + 1) * gamma;
    xstar = q / (q - 1);
    a = (q - 1) / (q + 1);

    % Verify asymptotic decay psi(x) -> 0 as x -> inf and f0(x) < 1 for x != xstar
    xs_grid = unique([1, linspace(1, 5*xstar, 5000), logspace(log10(xstar), 6, 15000)]);
    u_grid = log(xs_grid / xstar);
    Lu = (1 - a * exp(-u_grid)) ./ (1 + a * exp(q * u_grid));
    Sq = zeros(size(u_grid));
    nz = abs(u_grid) > 1e-10;
    % Stable evaluation of sinh(q*u)/sinh(u) for large |u|
    abs_u = abs(u_grid(nz));
    Sq(nz) = exp((q - 1) * abs_u) .* (1 - exp(-2 * q * abs_u)) ./ (1 - exp(-2 * abs_u));
    Sq(~nz) = q + (q * (q^2 - 1) / 6) * u_grid(~nz).^2;
    f0 = Lu .* Sq;

    assert(all(f0 > 0), 'f0 must be strictly positive on [1, inf)');
    assert(max(f0) <= 1 + 1e-12, 'f0 must not exceed 1');
    assert(f0(end) < 1e-4, 'f0(x) must decay to 0 as x -> inf');

    for it = 1:length(thetas)
        theta = thetas(it);
        chi = (theta * (1 + sigma * xs_grid.^(-q))) ./ (1 + theta * sigma * xs_grid.^(-q));
        psi = chi .* f0;
        [eta_grid, idx] = max(psi);

        % Refine maximizer continuously using fminbnd around grid peak
        lo = xs_grid(max(1, idx - 2));
        hi = xs_grid(min(length(xs_grid), idx + 2));
        neg_psi = @(x) -( ...
            ((theta * (1 + sigma * x.^(-q))) ./ (1 + theta * sigma * x.^(-q))) .* ...
            ((1 - a * (xstar ./ x)) ./ (1 + a * (x ./ xstar).^q)) .* ...
            ((abs(log(x ./ xstar)) <= 1e-10) .* q + ...
             (abs(log(x ./ xstar)) > 1e-10) .* ...
             (exp((q - 1) * abs(log(x ./ xstar))) .* ...
              (1 - exp(-2 * q * abs(log(x ./ xstar)))) ./ ...
              max(1 - exp(-2 * abs(log(x ./ xstar))), eps))) ...
        );
        [x_opt, neg_eta] = fminbnd(neg_psi, lo, hi, optimset('TolX', 1e-12));
        eta = max(eta_grid, -neg_eta);
        val_xstar = (theta * (1 + sigma * xstar^(-q))) / (1 + theta * sigma * xstar^(-q));

        assert(eta > 0 && eta < 1, 'eta(q, theta) must lie strictly in (0, 1)');
        assert(eta >= val_xstar - 1e-12, 'eta must be >= psi(x_*)');
        assert(eta <= chi(1) + 1e-12, 'eta must be <= chi_theta(1)');
        assert(abs(chi(1) - (theta * (1 + sigma)) / (1 + theta * sigma)) < 1e-12, ...
            'chi(1) formula mismatch');

        % Check second-order Taylor expansion at theta = 0.99 (delta = 0.01)
        if theta == 0.99
            delta = 1 - theta;
            eta_pred = 1 - ((q - 1) / (2 * q)) * delta - ((q^2 - 1) / (16 * q^2)) * delta^2;
            x_pred = xstar * exp(-3 * delta / (2 * q));
            assert(abs(eta - eta_pred) < 1e-5, ...
                sprintf('Taylor eta mismatch for q=%.1f: %.10f vs %.10f', q, eta, eta_pred));
            assert(abs(x_opt - x_pred) / x_pred < 1e-3, ...
                sprintf('Taylor x_opt mismatch for q=%.1f: %.8f vs %.8f', q, x_opt, x_pred));
        end

        eta_table(iq, it) = eta;
        fprintf('%6.1f %7.2f %12.8f %12.8f %12.5f %12.8f\n', q, theta, eta, val_xstar, x_opt, 1 - eta);
    end
end

%% Table B: Check contraction ratio on nonnormal & singular A, ill-conditioned Q
fprintf('\n--- Table B: Matrix contraction ratio & Q-linear convergence check ---\n');
fprintf('%4s %4s %8s %6s %10s %10s %10s %8s %10s\n', ...
    'n', 'q', 'kappa(Q)', 'theta', 'A_type', 'max_ratio', 'eta(q,th)', 'iters', 'final_res');

kappas = [1, 1e2, 1e4];
a_types = {'nonnormal', 'singular'};
test_configs = [
    3, 2.0, 0.80;
    4, 3.0, 0.90;
    3, 1.5, 0.50;
];
max_dg_ratio = 0;
max_inv_ratio = 0;

for ic = 1:size(test_configs, 1)
    n = test_configs(ic, 1);
    q = test_configs(ic, 2);
    theta = test_configs(ic, 3);
    gamma = q^q / (q - 1)^(q + 1);
    sigma = (q + 1) * gamma;
    it_idx = find(abs(thetas - theta) < 1e-12, 1);
    iq_idx = find(abs(qs - q) < 1e-12, 1);
    eta_bound = eta_table(iq_idx, it_idx);

    for ik = 1:length(kappas)
        kap = kappas(ik);
        % Build random HPD Q with lambda_min(Q) = 1 and lambda_max(Q) = kap
        [UQ, ~] = qr(randn(n) + 1i * randn(n));
        eigs_Q = logspace(0, log10(kap), n);
        eigs_Q(1) = 1; eigs_Q(end) = kap;
        Q = UQ * diag(eigs_Q) * UQ';
        Q = 0.5 * (Q + Q');

        for ia = 1:length(a_types)
            atype = a_types{ia};
            if strcmp(atype, 'nonnormal')
                % Upper-triangular-like strongly nonnormal matrix
                A_raw = triu(randn(n) + 1i * randn(n), 0) + 2 * diag(ones(n-1, 1), 1);
            else
                % Strictly singular nonnormal matrix (rank n-1 or less)
                [U1, ~] = qr(randn(n) + 1i * randn(n));
                [V1, ~] = qr(randn(n) + 1i * randn(n));
                sv = linspace(1, 0.2, n);
                sv(end) = 0;
                A_raw = U1 * diag(sv) * V1';
            end
            A = A_raw * (sqrt(theta * gamma) / norm(A_raw, 2));
            assert(abs(norm(A, 2)^2 - theta * gamma) < 1e-12 * theta * gamma);

            % Helper inline via anonymous functions for Hermitian matrix power
            % Test 40 random pairs X, Y in K = {Q <= X <= Q + ||A||_2^2 I}
            normA2 = norm(A, 2)^2;
            max_ratio = 0;
            for ip = 1:40
                Z1 = randn(n) + 1i * randn(n); Z1 = Z1' * Z1; Z1 = Z1 / norm(Z1, 2);
                Z2 = randn(n) + 1i * randn(n); Z2 = Z2' * Z2; Z2 = Z2 / norm(Z2, 2);
                X = Q + rand() * normA2 * Z1; X = 0.5 * (X + X');
                Y = Q + rand() * normA2 * Z2; Y = 0.5 * (Y + Y');

                [UX, EX] = eig(X); eX = max(real(diag(EX)), 1);
                [UY, EY] = eig(Y); eY = max(real(diag(EY)), 1);
                XmQ = UX * diag(eX.^(-q)) * UX';
                YmQ = UY * diag(eY.^(-q)) * UY';
                GX = Q + A' * XmQ * A; GX = 0.5 * (GX + GX');
                GY = Q + A' * YmQ * A; GY = 0.5 * (GY + GY');

                [UGX, EGX] = eig(GX); eGX = max(real(diag(EGX)), 1);
                [UGY, EGY] = eig(GY); eGY = max(real(diag(EGY)), 1);

                Rinv_X = UX * diag((gamma + sigma * (eX - 1)).^(-0.5)) * UX';
                Rinv_Y = UY * diag((gamma + sigma * (eY - 1)).^(-0.5)) * UY';
                Rinv_GX = UGX * diag((gamma + sigma * (eGX - 1)).^(-0.5)) * UGX';
                Rinv_GY = UGY * diag((gamma + sigma * (eGY - 1)).^(-0.5)) * UGY';

                dXY = norm(Rinv_X * (X - Y) * Rinv_Y, 'fro');
                dGXY = norm(Rinv_GX * (GX - GY) * Rinv_GY, 'fro');
                if dXY > 1e-13
                    max_ratio = max(max_ratio, dGXY / dXY);
                end
            end
            assert(max_ratio <= eta_bound + 1e-11, ...
                sprintf('Contraction violation: ratio=%.10f > eta=%.10f', max_ratio, eta_bound));

            % Verify fixed-point iteration X_{k+1} = Q + A^* X_k^{-q} A against eta^k bound
            [UX0, ~] = qr(randn(n) + 1i * randn(n));
            Xk = UX0 * diag(0.5 + 10 * rand(n, 1)) * UX0';
            Xk = 0.5 * (Xk + Xk');
            % Advance 2 steps so X_2 lies in K
            for s = 1:2
                [UXk, EXk] = eig(Xk); eXk = real(diag(EXk));
                Xk = Q + A' * (UXk * diag(eXk.^(-q)) * UXk') * A;
                Xk = 0.5 * (Xk + Xk');
            end
            X2 = Xk;
            % Run to convergence to get high-accuracy X_*
            for k = 1:400
                [UXk, EXk] = eig(Xk); eXk = real(diag(EXk));
                Xnext = Q + A' * (UXk * diag(eXk.^(-q)) * UXk') * A;
                Xnext = 0.5 * (Xnext + Xnext');
                rel_step = norm(Xnext - Xk, 'fro') / norm(Xnext, 'fro');
                Xk = Xnext;
                if rel_step < 1e-14
                    break;
                end
            end
            Xstar = Xk;
            iters = k;
            [UXs, EXs] = eig(Xstar); eXs = max(real(diag(EXs)), 1);
            res = norm(Xstar - Q - A' * (UXs * diag(eXs.^(-q)) * UXs') * A, 'fro') / norm(Xstar, 'fro');
            assert(res < 1e-12, sprintf('Fixed-point residual too large: %.2e', res));

            % Check d(X_{2+j}, X_*) <= eta^j * d(X_2, X_*)
            Rinv_Xs = UXs * diag((gamma + sigma * (eXs - 1)).^(-0.5)) * UXs';
            Xk = X2;
            [UX2, EX2] = eig(Xk); eX2 = max(real(diag(EX2)), 1);
            Rinv_2 = UX2 * diag((gamma + sigma * (eX2 - 1)).^(-0.5)) * UX2';
            d0 = norm(Rinv_2 * (Xk - Xstar) * Rinv_Xs, 'fro');
            for j = 1:min(iters, 30)
                [UXk, EXk] = eig(Xk); eXk = max(real(diag(EXk)), 1);
                Xk = Q + A' * (UXk * diag(eXk.^(-q)) * UXk') * A;
                Xk = 0.5 * (Xk + Xk');
                [UXk, EXk] = eig(Xk); eXk = max(real(diag(EXk)), 1);
                Rinv_k = UXk * diag((gamma + sigma * (eXk - 1)).^(-0.5)) * UXk';
                dj = norm(Rinv_k * (Xk - Xstar) * Rinv_Xs, 'fro');
                if d0 > 1e-12
                    assert(dj <= eta_bound^j * d0 + 1e-12, ...
                        sprintf('Step %d violated eta^j bound: %.3e > %.3e', j, dj, eta_bound^j * d0));
                end
            end

            fprintf('%4d %4.1f %8.0e %6.2f %10s %10.6f %10.6f %8d %10.2e\n', ...
                n, q, kap, theta, atype, max_ratio, eta_bound, iters, res);

            % --- Table C check (Corollary 3.7): fixed-norm Frechet operator norm ---
            % Build orthonormal basis of H_n over R with Frobenius inner product.
            basis = cell(n^2, 1);
            idx_b = 0;
            for r_i = 1:n
                idx_b = idx_b + 1;
                E = zeros(n); E(r_i, r_i) = 1;
                basis{idx_b} = E;
            end
            for r_i = 1:n
                for c_i = (r_i + 1):n
                    idx_b = idx_b + 1;
                    E = zeros(n); E(r_i, c_i) = 1 / sqrt(2); E(c_i, r_i) = 1 / sqrt(2);
                    basis{idx_b} = E;
                    idx_b = idx_b + 1;
                    E = zeros(n); E(r_i, c_i) = 1i / sqrt(2); E(c_i, r_i) = -1i / sqrt(2);
                    basis{idx_b} = E;
                end
            end
            R_Xs = UXs * diag((gamma + sigma * (eXs - 1)).^(0.5)) * UXs';
            e_i = repmat(eXs(:), 1, n);
            e_j = repmat(eXs(:)', n, 1);
            de = e_j - e_i;
            Gmat = (e_i.^(-q) - e_j.^(-q)) ./ de;
            near = abs(de) < 1e-10 * (e_i + e_j);
            Gmat(near) = q * (0.5 * (e_i(near) + e_j(near))).^(-q - 1);
            % Matrix of weighted DG(X_*) on H_n: H_hat |-> -R^{-1} A^* G(R H_hat R) A R^{-1}
            DG_mat = zeros(n^2, n^2);
            for jb = 1:n^2
                H_in = R_Xs * basis{jb} * R_Xs;
                GH = UXs * (Gmat .* (UXs' * H_in * UXs)) * UXs';
                H_out = -Rinv_Xs * (A' * GH * A) * Rinv_Xs;
                H_out = 0.5 * (H_out + H_out');
                for ib = 1:n^2
                    DG_mat(ib, jb) = real(sum(sum(conj(basis{ib}) .* H_out)));
                end
            end
            dg_norm = norm(DG_mat, 2);
            df_inv_norm = norm(inv(eye(n^2) - DG_mat), 2);
            inv_bound = 1 / (1 - eta_bound);
            assert(dg_norm <= eta_bound + 1e-11, ...
                sprintf('Frechet norm violation: %.10f > %.10f', dg_norm, eta_bound));
            assert(df_inv_norm <= inv_bound + 1e-10, ...
                sprintf('Inverse norm violation: %.10f > %.10f', df_inv_norm, inv_bound));
            max_dg_ratio = max(max_dg_ratio, dg_norm / eta_bound);
            max_inv_ratio = max(max_inv_ratio, df_inv_norm / inv_bound);
        end
    end
end

fprintf('\n--- Table C: Corollary 3.7 Frechet norm & boundary sharpness ---\n');
fprintf('18 interior cases: max ||DG(X_*)|| / eta = %.6f (<= 1), max ||DF(X_*)^-1|| * (1-eta) = %.6f (<= 1)\n', ...
    max_dg_ratio, max_inv_ratio);

% Boundary sharpness check: Q = I_n, A = c_*(q) S (+) 0_{n-2}, X_* = x_* I_2 (+) I_{n-2}
S2 = [0, 1; 1, 0];
H2 = [1, 0; 0, -1];
max_bdry_err = 0;
for n_b = [2, 3]
    for q_b = [1.5, 2.0, 3.0]
        cs = sqrt(q_b^q_b / (q_b - 1)^(q_b + 1));
        xs = q_b / (q_b - 1);
        Ab = zeros(n_b); Ab(1:2, 1:2) = cs * S2;
        Xb = eye(n_b);   Xb(1:2, 1:2) = xs * eye(2);
        Hb = zeros(n_b); Hb(1:2, 1:2) = H2;
        ev = diag(Xb);
        ei = repmat(ev, 1, n_b); ej = repmat(ev', n_b, 1);
        de = ej - ei;
        Gb = (ei.^(-q_b) - ej.^(-q_b)) ./ de;
        nr = abs(de) < 1e-12 * (ei + ej);
        Gb(nr) = q_b * (0.5 * (ei(nr) + ej(nr))).^(-q_b - 1);
        DF_H = Hb + Ab' * (Gb .* Hb) * Ab;
        err_b = norm(DF_H, 'fro');
        assert(err_b < 1e-14, sprintf('Boundary singularity failed: n=%d, q=%.1f, err=%.2e', n_b, q_b, err_b));
        max_bdry_err = max(max_bdry_err, err_b);
        fprintf('Boundary n=%d, q=%.1f: ||DF(X_*)(H_0)||_F = %.2e\n', n_b, q_b, err_b);
    end
end
fprintf('Max boundary residual: %.2e\n', max_bdry_err);

fprintf('\nALL INTERIOR CONTRACTION AND FRECHET ASSERTIONS PASSED.\n');
