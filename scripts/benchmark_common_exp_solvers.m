%% benchmark_common_exp_solvers.m
% Benchmarks four solvers for the common-exponent matrix equation
%   X - sum_{k=1}^m P_k X^{-q} P_k = Q,   q = 3, m = 3,
% across dimensions n in {50, 200, 500} with noncommuting PSD coefficients P_k
% of rank floor(n/2) scaled to ||P_k||_2 = 3.5 (so M_ub = q * sum ||P_k||_2^2 = 110.25)
% and Q with mu = 1, kappa(Q) = 10.
%
% Compares:
%   1. Ordinary iteration:  X_{j+1} = Q + C(X_j^{-q})  (fails to converge)
%   2. Relaxed iteration:   Theorem 5.1, rho = M_ub / (M_ub + 2)
%   3. B-free restarted NAG on interior domain {Y >= tau*mu*I}, tau = 0.95
%      (no artificial Cholesky shift; M_tau = tau^{-q-1} * M_ub)
%   4. Matrix-free G-PCG Newton with Armijo backtracking (c1 = 1e-4) and
%      forcing term zeta_j = min(1e-2, 0.1 * res_j).
%
% All four solver helper functions are warmed up before timing. Wall-clock
% times report the median of n_reps runs per dimension.
%
% Run from simax/:
%   matlab -batch "run('scripts/benchmark_common_exp_solvers.m')"

rng(20261227, 'twister');

q = 3;
m = 3;
p_norm = 3.5;
tol = 1e-12;
tau = 0.95;
c1 = 1e-4;
ns = [50, 200, 500];
n_reps = 3;

fprintf('=== Common-Exponent Solver Benchmark (q=%d, m=%d, M_ub=%.2f, tau=%.2f, reps=%d) ===\n', ...
    q, m, q * m * p_norm^2, tau, n_reps);

% --- Full JIT warm-up across ALL FOUR solver functions ---
[Qw, Cw, M_ubw] = make_instance(20, m, p_norm, q);
run_ordinary(Qw, Cw, q, tol, 10);
run_relaxed(Qw, Cw, q, M_ubw, tol, 2000);
run_nag(Qw, Cw, q, M_ubw, tau, 1.0, tol, 1500);
run_gpcg_newton(Qw, Cw, q, tol, c1, 25);
clear Qw Cw M_ubw;

% Reset RNG for clean reproducible benchmark instances
rng(20261227, 'twister');

fprintf('\n%4s %7s | %10s | %19s | %24s | %27s | %10s\n', ...
    'n', 'M_ub', 'Ord_res', 'Relaxed(it,s,res)', 'NAG(it,rst,s,res)', 'G-PCG-N(it,CG,s,res)', 'max_diff');
fprintf('%s\n', repmat('-', 1, 118));

for in = 1:length(ns)
    n = ns(in);
    [Q, C_op, M_ub] = make_instance(n, m, p_norm, q);
    mu = 1.0;

    % 1. Ordinary iteration (capped at 50 steps)
    ord_res = run_ordinary(Q, C_op, q, tol, 50);
    assert(ord_res > 1e-3, sprintf('Expected ordinary iteration to fail for n=%d, got %.2e', n, ord_res));

    % 2. Relaxed iteration (Theorem 5.1)
    t_rels = zeros(n_reps, 1);
    for r = 1:n_reps
        t0 = tic;
        [X_rel, rel_it, rel_res] = run_relaxed(Q, C_op, q, M_ub, tol, 2000);
        t_rels(r) = toc(t0);
    end
    t_rel = median(t_rels);
    assert(rel_it > 0 && rel_res < tol, sprintf('Relaxed failed for n=%d: res=%.2e', n, rel_res));

    % 3. B-free Restarted NAG on interior domain {Y >= tau*mu*I}
    t_nags = zeros(n_reps, 1);
    for r = 1:n_reps
        t0 = tic;
        [X_nag, nag_it, restarts, nag_res] = run_nag(Q, C_op, q, M_ub, tau, mu, tol, 1500);
        t_nags(r) = toc(t0);
    end
    t_nag = median(t_nags);
    assert(nag_it > 0 && nag_res < tol, sprintf('NAG failed for n=%d: res=%.2e', n, nag_res));

    % 4. Matrix-free G-PCG Newton with Armijo backtracking
    t_nws = zeros(n_reps, 1);
    for r = 1:n_reps
        t0 = tic;
        [X_nw, nw_it, total_cg, nw_res, last_steps] = run_gpcg_newton(Q, C_op, q, tol, c1, 25);
        t_nws(r) = toc(t0);
    end
    t_nw = median(t_nws);
    assert(nw_res < tol, sprintf('G-PCG Newton failed for n=%d: res=%.2e', n, nw_res));

    % Cross-check all three converged solutions agree to < 1e-10
    d12 = norm(X_rel - X_nag, 'fro') / norm(X_nw, 'fro');
    d13 = norm(X_rel - X_nw, 'fro') / norm(X_nw, 'fro');
    d23 = norm(X_nag - X_nw, 'fro') / norm(X_nw, 'fro');
    max_diff = max([d12, d13, d23]);
    assert(max_diff < 1e-10, sprintf('Solutions disagree for n=%d: max_diff=%.2e', n, max_diff));

    fprintf('%4d %7.2f | %10.2e | %4d, %5.3fs, %7.1e | %3d, r=%d, %5.3fs, %7.1e | %2d, %2dCG, %5.3fs, %7.1e | %10.2e\n', ...
        n, M_ub, ord_res, rel_it, t_rel, rel_res, nag_it, restarts, t_nag, nag_res, nw_it, total_cg, t_nw, nw_res, max_diff);
    fprintf('     Armijo step lengths (G-PCG-N): %s\n', mat2str(last_steps));
end

fprintf('\nALL SOLVER BENCHMARK ASSERTIONS PASSED.\n');

%% Local helpers
function [Q, C_op, M_ub] = make_instance(n, m, p_norm, q)
    [UQ, ~] = qr(randn(n));
    Q = UQ * diag(logspace(0, 1, n)) * UQ';
    Q = 0.5 * (Q + Q');
    Ps = cell(m, 1);
    r_k = floor(n / 2);
    for k = 1:m
        G = randn(n, r_k);
        Pk = (G * G') / n;
        Pk = 0.5 * (Pk + Pk');
        Ps{k} = p_norm * (Pk / norm(Pk, 2));
    end
    C_op = @(H) apply_C(Ps, H);
    C_ub = sum(cellfun(@(P) norm(P, 2)^2, Ps));
    M_ub = q * C_ub; % lambda_min(Q) = 1
end

function out = apply_C(Ps, H)
    out = zeros(size(H));
    for k = 1:numel(Ps)
        out = out + Ps{k} * H * Ps{k};
    end
end

function ord_res = run_ordinary(Q, C_op, q, tol, max_it)
    normQ = norm(Q, 'fro');
    X = Q;
    ord_res = nan;
    for it = 1:max_it
        [V, E] = eig(X); e = real(diag(E));
        GX = Q + C_op(V * diag(e.^(-q)) * V'); GX = 0.5 * (GX + GX');
        ord_res = norm(X - GX, 'fro') / (norm(X, 'fro') + normQ);
        if ord_res < tol
            break;
        end
        X = GX;
    end
end

function [X, rel_it, rel_res] = run_relaxed(Q, C_op, q, M_ub, tol, max_it)
    rho = M_ub / (M_ub + 2);
    normQ = norm(Q, 'fro');
    X = Q;
    rel_it = 0;
    rel_res = nan;
    for it = 1:max_it
        [V, E] = eig(X); e = real(diag(E));
        GX = Q + C_op(V * diag(e.^(-q)) * V'); GX = 0.5 * (GX + GX');
        rel_res = norm(X - GX, 'fro') / (norm(X, 'fro') + normQ);
        if rel_res < tol
            rel_it = it - 1;
            break;
        end
        X = rho * X + (1 - rho) * GX;
        X = 0.5 * (X + X');
    end
end

function [X, nag_it, restarts, nag_res] = run_nag(Q, C_op, q, M_ub, tau, mu, tol, max_it)
    n = size(Q, 1);
    normQ = norm(Q, 'fro');
    M_tau = tau^(-q - 1) * M_ub;
    alpha = 1 / (1 + M_tau);
    beta = (sqrt(1 + M_tau) - 1) / (sqrt(1 + M_tau) + 1);
    tau_mu_I = (tau * mu) * eye(n);

    X = Q;
    Y = Q;
    nag_it = 0;
    nag_res = nan;
    restarts = 0;
    for it = 1:max_it
        [V, E] = eig(Y); e = real(diag(E));
        GY = Q + C_op(V * diag(e.^(-q)) * V'); GY = 0.5 * (GY + GY');
        Xnew = (1 - alpha) * Y + alpha * GY; Xnew = 0.5 * (Xnew + Xnew');
        step_rel = norm(Xnew - Y, 'fro') / (norm(Y, 'fro') + normQ);
        if step_rel < 5 * alpha * tol
            [VX, EX] = eig(Xnew); eX = real(diag(EX));
            GXnew = Q + C_op(VX * diag(eX.^(-q)) * VX'); GXnew = 0.5 * (GXnew + GXnew');
            exact_res = norm(Xnew - GXnew, 'fro') / (norm(Xnew, 'fro') + normQ);
            if exact_res < tol
                nag_it = it;
                nag_res = exact_res;
                X = Xnew;
                break;
            end
        end
        Ycand = Xnew + beta * (Xnew - X); Ycand = 0.5 * (Ycand + Ycand');
        % Strict interior feasibility check (no artificial shift hack)
        [~, flag] = chol(Ycand - tau_mu_I);
        if flag == 0
            Y = Ycand;
        else
            Y = Xnew;
            restarts = restarts + 1;
        end
        X = Xnew;
    end
end

function [X, nw_it, total_cg, nw_res, step_hist] = run_gpcg_newton(Q, C_op, q, tol, c1, max_it)
    n = size(Q, 1);
    normQ = norm(Q, 'fro');
    X = Q;
    nw_it = 0;
    total_cg = 0;
    nw_res = nan;
    step_hist = [];
    for it = 1:max_it
        [V, E] = eig(X); e = real(diag(E));
        FX = X - Q - C_op(V * diag(e.^(-q)) * V'); FX = 0.5 * (FX + FX');
        normFX = norm(FX, 'fro');
        nw_res = normFX / (norm(X, 'fro') + normQ);
        if nw_res < tol
            nw_it = it - 1;
            break;
        end
        % Divided-difference matrix Gmat(i,j) = g_q(e_i, e_j)
        Ei = repmat(e(:), 1, n);
        Ej = repmat(e(:)', n, 1);
        diff_e = Ej - Ei;
        Gmat = (Ei.^(-q) - Ej.^(-q)) ./ diff_e;
        near = abs(diff_e) < 1e-10 * (Ei + Ej);
        Gmat(near) = q * (0.5 * (Ei(near) + Ej(near))).^(-q - 1);
        G_op = @(H) V * (Gmat .* (V' * H * V)) * V';

        % CG in G-inner product for (I + C*G)(Delta) = -FX
        Delta = zeros(n);
        z = -FX;
        r_cg = G_op(z);
        p = z;
        q_cg = r_cg;
        rz = sum(sum(r_cg .* z));
        zeta_j = min(1e-2, 0.1 * nw_res);
        cg_tol = zeta_j * normFX;
        for cg = 1:150
            w_cg = p + C_op(q_cg); w_cg = 0.5 * (w_cg + w_cg');
            a_cg = rz / sum(sum(q_cg .* w_cg));
            Delta = Delta + a_cg * p;
            z = z - a_cg * w_cg;
            total_cg = total_cg + 1;
            if norm(z, 'fro') <= cg_tol
                break;
            end
            r_cg = G_op(z);
            rz_new = sum(sum(r_cg .* z));
            b_cg = rz_new / rz;
            p = z + b_cg * p;
            q_cg = r_cg + b_cg * q_cg;
            rz = rz_new;
        end

        % Armijo backtracking maintaining SPD and sufficient decrease of ||F||_F
        step = 1.0;
        accepted = false;
        while step > 1e-8
            Xcand = X + step * Delta; Xcand = 0.5 * (Xcand + Xcand');
            [~, flag] = chol(Xcand);
            if flag == 0
                [Vc, Ec] = eig(Xcand); ec = real(diag(Ec));
                Fc = Xcand - Q - C_op(Vc * diag(ec.^(-q)) * Vc');
                if norm(Fc, 'fro') <= (1 - c1 * step * (1 - zeta_j)) * normFX
                    X = Xcand;
                    step_hist(end + 1) = step; %#ok<AGROW>
                    accepted = true;
                    break;
                end
            end
            step = 0.5 * step;
        end
        assert(accepted, sprintf('Armijo backtracking failed for n=%d, it=%d', n, it));
    end
end
