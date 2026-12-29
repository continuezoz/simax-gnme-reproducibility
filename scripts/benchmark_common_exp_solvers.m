%% benchmark_common_exp_solvers.m
% Benchmarks six solvers for the common-exponent matrix equation
%   X - sum_{k=1}^m P_k X^{-q} P_k = Q,   q = 3, m = 3,
% across dimensions n in {50, 200, 500} with noncommuting PSD coefficients P_k
% of rank floor(n/2) scaled to ||P_k||_2 = 3.5 (so M_ub = q * sum ||P_k||_2^2 = 110.25)
% and Q with mu = 1, kappa(Q) = 10.
%
% Compares:
%   1. Ordinary iteration:  X_{j+1} = Q + C(X_j^{-q})  (fails to converge)
%   2. Relaxed iteration:   Theorem 5.1, rho = M_ub / (M_ub + 2)
%   3. B-free restarted NAG on interior domain {Y >= tau*mu*I}, tau = 0.95
%      (with B-free pre-image gradient restart and feasibility restart;
%      no artificial Cholesky shift; M_tau = tau^{-q-1} * M_ub)
%   4. Anderson-accelerated relaxation (Algorithm AA, depth m_aa = 5,
%      Walker & Ni, SINUM 49(4):1715-1735, 2011) with SPD Cholesky safeguard
%   5. Unpreconditioned Jacobian-free Newton-GMRES (unrestarted, max 150)
%      with Armijo backtracking (c1 = 1e-4) and Eisenstat-Walker forcing
%   6. Jacobian-free G-PCG Newton with Armijo backtracking (c1 = 1e-4) and
%      forcing term zeta_j = min(1e-2, 0.1 * res_j).
%
% Divided differences g_q(x, y) are evaluated via the cancellation-free
% hyperbolic representation (2.3), verified against 50-digit vpa below.
%
% Also runs Part 2 stress tests validating (a) B-free gradient restarts on
% the n = 2 oscillating instance and (b) Armijo step damping followed by
% unit-step quadratic convergence on a misaligned-start instance.
%
% All six solver helper functions are warmed up before timing. Wall-clock
% times report the median of n_reps runs per dimension.
%
% Run from the repository root (or simax/):
%   matlab -batch "run('scripts/benchmark_common_exp_solvers.m')"

%% Part 0: Verify cancellation-free divided-difference evaluation vs 50-digit vpa
q_chk = 3;
e_test = [1, 1 + 1e-12, 1 + 1e-8, 1 + 1e-5, 1 + 1e-4, 1.001, 2, 10, 1e4];
G_dbl = eval_gq_matrix(e_test, q_chk);
old_d = digits(50);
e_vpa = vpa(e_test);
G_ref = zeros(numel(e_test));
for ii = 1:numel(e_test)
    for jj = 1:numel(e_test)
        if ii == jj
            G_ref(ii, jj) = double(q_chk * e_vpa(ii)^(-q_chk - 1));
        else
            G_ref(ii, jj) = double((e_vpa(ii)^(-q_chk) - e_vpa(jj)^(-q_chk)) / (e_vpa(jj) - e_vpa(ii)));
        end
    end
end
digits(old_d);
gq_rel_err = max(abs(G_dbl(:) - G_ref(:)) ./ abs(G_ref(:)));
assert(gq_rel_err < 1e-14, sprintf('eval_gq_matrix accuracy check failed: %.2e', gq_rel_err));
fprintf('=== Divided-difference cancellation-free check: max rel err = %.2e (vs 50-digit vpa) ===\n', gq_rel_err);

rng(20261227, 'twister');

q = 3;
m = 3;
p_norm = 3.5;
m_aa = 5;
tol = 1e-12;
tau = 0.95;
c1 = 1e-4;
ns = [50, 200, 500];
n_reps = 3;

fprintf('=== Common-Exponent Solver Benchmark (q=%d, m=%d, M_ub=%.2f, tau=%.2f, m_aa=%d, reps=%d) ===\n', ...
    q, m, q * m * p_norm^2, tau, m_aa, n_reps);

% --- Full JIT warm-up across ALL SIX solver functions ---
[Qw, Cw, M_ubw] = make_instance(20, m, p_norm, q);
run_ordinary(Qw, Cw, q, tol, 10);
run_relaxed(Qw, Cw, q, M_ubw, tol, 2000);
run_nag(Qw, Cw, q, M_ubw, tau, 1.0, tol, 1500, true);
run_anderson_relaxed(Qw, Cw, q, M_ubw, tol, 1500, m_aa);
run_newton_gmres(Qw, Cw, q, tol, c1, 25);
run_gpcg_newton(Qw, Cw, q, tol, c1, 25);
clear Qw Cw M_ubw;

% Reset RNG for clean reproducible benchmark instances
rng(20261227, 'twister');

fprintf('\n%4s %7s | %8s | %20s | %24s | %24s | %24s | %24s | %8s\n', ...
    'n', 'M_ub', 'Ord_res', 'Relaxed(it,s,res)', 'NAG(it,rf/rg,s,res)', ...
    'AA-5(it,sg,s,res)', 'N-GMRES(it,mv,s,res)', 'G-PCG-N(it,CG,s,res)', 'max_diff');
fprintf('%s\n', repmat('-', 1, 156));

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
        [X_nag, nag_it, r_feas, r_grad, nag_res] = run_nag(Q, C_op, q, M_ub, tau, mu, tol, 1500, true);
        t_nags(r) = toc(t0);
    end
    t_nag = median(t_nags);
    assert(nag_it > 0 && nag_res < tol, sprintf('NAG failed for n=%d: res=%.2e', n, nag_res));

    % 4. Anderson-accelerated relaxation (Algorithm AA, m_aa = 5, SPD safeguard)
    t_aas = zeros(n_reps, 1);
    for r = 1:n_reps
        t0 = tic;
        [X_aa, aa_it, aa_sg, aa_res] = run_anderson_relaxed(Q, C_op, q, M_ub, tol, 1500, m_aa);
        t_aas(r) = toc(t0);
    end
    t_aa = median(t_aas);
    assert(aa_it > 0 && aa_res < tol, sprintf('Anderson failed for n=%d: res=%.2e', n, aa_res));

    % 5. Unpreconditioned Jacobian-free Newton-GMRES with Armijo backtracking
    t_gms = zeros(n_reps, 1);
    for r = 1:n_reps
        t0 = tic;
        [X_gm, gm_it, gm_inner, gm_mv, gm_res, gm_steps] = run_newton_gmres(Q, C_op, q, tol, c1, 25);
        t_gms(r) = toc(t0);
    end
    t_gm = median(t_gms);
    assert(gm_res < tol, sprintf('Newton-GMRES failed for n=%d: res=%.2e', n, gm_res));

    % 6. Jacobian-free G-PCG Newton with Armijo backtracking
    t_nws = zeros(n_reps, 1);
    for r = 1:n_reps
        t0 = tic;
        [X_nw, nw_it, total_cg, nw_res, last_steps] = run_gpcg_newton(Q, C_op, q, tol, c1, 25);
        t_nws(r) = toc(t0);
    end
    t_nw = median(t_nws);
    assert(nw_res < tol, sprintf('G-PCG Newton failed for n=%d: res=%.2e', n, nw_res));

    % Cross-check all five converged solutions agree to < 1e-10
    diffs = [ ...
        norm(X_rel - X_nw, 'fro'), ...
        norm(X_nag - X_nw, 'fro'), ...
        norm(X_aa  - X_nw, 'fro'), ...
        norm(X_gm  - X_nw, 'fro') ] / norm(X_nw, 'fro');
    max_diff = max(diffs);
    assert(max_diff < 1e-10, sprintf('Solutions disagree for n=%d: max_diff=%.2e', n, max_diff));

    fprintf('%4d %7.2f | %8.2e | %4d/%5.3f/%7.1e | %3d r=%d/%d/%5.3f/%7.1e | %3d sg=%d/%5.3f/%7.1e | %2d/%2d(mv=%2d)/%5.3f/%7.1e | %2d/%2d/%5.3f/%7.1e | %8.2e\n', ...
        n, M_ub, ord_res, rel_it, t_rel, rel_res, nag_it, r_feas, r_grad, t_nag, nag_res, ...
        aa_it, aa_sg, t_aa, aa_res, gm_it, gm_inner, gm_mv, t_gm, gm_res, ...
        nw_it, total_cg, t_nw, nw_res, max_diff);
    fprintf('     Armijo steps: N-GMRES=%s | G-PCG-N=%s\n', mat2str(gm_steps), mat2str(last_steps));
end

%% Part 2: Stress validation (gradient restarts and Armijo damping)
fprintf('\n=== Part 2: Stress Tests (Gradient Restarts & Armijo Backtracking) ===\n');

% 2a. n = 2 oscillating instance: B-free gradient restarts sharply reduce iterations
q2 = 3; Q2 = eye(2);
u2 = [1; 0]; v2 = [3/5; 4/5];
P2_1 = 2 * (u2 * u2'); P2_2 = 2 * (v2 * v2');
C2_op = @(H) P2_1 * H * P2_1 + P2_2 * H * P2_2;
M2 = 408 / 25;
[X2_rel, rel2_it, rel2_res] = run_relaxed(Q2, C2_op, q2, M2, tol, 500);
[X2_nf, nf2_it, rf2_a, rg2_a, nf2_res] = run_nag(Q2, C2_op, q2, M2, tau, 1.0, tol, 500, false);
[X2_ng, ng2_it, rf2_b, rg2_b, ng2_res] = run_nag(Q2, C2_op, q2, M2, tau, 1.0, tol, 500, true);
assert(rel2_res < tol && nf2_res < tol && ng2_res < tol);
assert(rg2_b > 0 && ng2_it < nf2_it, 'Expected B-free gradient restarts to trigger and accelerate');
assert(max([norm(X2_rel - X2_nf, 'fro'), norm(X2_rel - X2_ng, 'fro')]) / norm(X2_rel, 'fro') < 1e-10);
fprintf('  2a (n=2, M=408/25): Relaxed=%d it (res=%.2e); NAG(feas-only)=%d it (rf=%d,rg=%d); NAG(feas+grad)=%d it (rf=%d,rg=%d,res=%.2e)\n', ...
    rel2_it, rel2_res, nf2_it, rf2_a, rg2_a, ng2_it, rf2_b, rg2_b, ng2_res);

% 2b. Misaligned-start stress test activating Armijo backtracking in Newton solvers
rng(20261227, 'twister');
ns_s = 100; qs_s = 3; ms_s = 3; ps_norm = 15.0;
[UQs, ~] = qr(randn(ns_s));
Qs = UQs * diag(logspace(0, 2, ns_s)) * UQs'; Qs = 0.5 * (Qs + Qs');
Ps_s = cell(ms_s, 1);
for ks = 1:ms_s
    [Uk, ~] = qr(randn(ns_s));
    Pk = Uk * diag([ones(1, 10), zeros(1, ns_s - 10)]) * Uk';
    Ps_s{ks} = ps_norm * Pk;
end
Cs_op = @(H) apply_C(Ps_s, H);
M_ubs = qs_s * ms_s * ps_norm^2;
[U0s, ~] = qr(randn(ns_s));
X0s = U0s * diag(logspace(0, 1, ns_s)) * U0s'; X0s = 0.5 * (X0s + X0s');
[Xs_nw, nws_it, nws_cg, nws_res, nws_steps] = run_gpcg_newton(Qs, Cs_op, qs_s, tol, c1, 40, X0s);
[Xs_gm, gms_it, gms_in, gms_mv, gms_res, gms_steps] = run_newton_gmres(Qs, Cs_op, qs_s, tol, c1, 40, X0s);
[Xs_aa, aas_it, aas_sg, aas_res] = run_anderson_relaxed(Qs, Cs_op, qs_s, M_ubs, tol, 3000, m_aa);
[Xs_nf, nfs_it, rfs_a, rgs_a, nfs_res] = run_nag(Qs, Cs_op, qs_s, M_ubs, tau, 1.0, tol, 3000, false);
[Xs_ng, ngs_it, rfs_b, rgs_b, ngs_res] = run_nag(Qs, Cs_op, qs_s, M_ubs, tau, 1.0, tol, 3000, true);
assert(nws_res < tol && gms_res < tol && aas_res < tol && nfs_res < tol && ngs_res < tol);
assert(any(nws_steps < 1) && nws_steps(end) == 1, 'Expected Armijo damping followed by unit steps');
assert(rgs_b > 0, 'Expected gradient restart to trigger in stress test');
diff_s = max([norm(Xs_nw - Xs_gm, 'fro'), norm(Xs_nw - Xs_aa, 'fro'), ...
              norm(Xs_nw - Xs_nf, 'fro'), norm(Xs_nw - Xs_ng, 'fro')]) / norm(Xs_nw, 'fro');
assert(diff_s < 1e-10, sprintf('Stress test solutions disagree: %.2e', diff_s));
fprintf('  2b (n=%d, kappa(Q)=100, M_ub=%.0f, misaligned X0):\n', ns_s, M_ubs);
fprintf('     G-PCG-N: %d it, %d CG, res=%.2e, damped=%d/%d, min_step=%.6g, end_unit_steps=%d\n', ...
    nws_it, nws_cg, nws_res, sum(nws_steps < 1), numel(nws_steps), min(nws_steps), sum(nws_steps == 1));
fprintf('     N-GMRES: %d it, %d inner (mv=%d), res=%.2e, damped=%d/%d, min_step=%.6g\n', ...
    gms_it, gms_in, gms_mv, gms_res, sum(gms_steps < 1), numel(gms_steps), min(gms_steps));
fprintf('     AA-5 (X0=Q): %d it (sg=%d, res=%.2e)\n', aas_it, aas_sg, aas_res);
fprintf('     NAG(feas-only, X0=Q): %d it (rf=%d,rg=%d,res=%.2e); NAG(feas+grad, X0=Q): %d it (rf=%d,rg=%d,res=%.2e); max_diff=%.2e\n', ...
    nfs_it, rfs_a, rgs_a, nfs_res, ngs_it, rfs_b, rgs_b, ngs_res, diff_s);

fprintf('\nALL SOLVER BENCHMARK ASSERTIONS PASSED.\n');

%% Local helpers
function Gmat = eval_gq_matrix(e, q)
    % Cancellation-free evaluation of g_q(e_i, e_j) via hyperbolic identity (2.3).
    e = e(:);
    Ei = repmat(e, 1, numel(e));
    Ej = Ei';
    M = max(Ei, Ej);
    m = min(Ei, Ej);
    a = 0.5 * log1p((M - m) ./ m);
    Gmat = zeros(size(Ei));
    small = a <= 1e-4;
    if any(small(:))
        as = a(small);
        q2 = q * q;
        Sq = q * (1 + ((q2 - 1) / 6) * as.^2 + ((q2 - 1) * (3 * q2 - 7) / 360) * as.^4);
        Gmat(small) = (M(small) .* m(small)).^(-(q + 1) / 2) .* Sq;
    end
    large = ~small;
    if any(large(:))
        al = a(large);
        Gmat(large) = (1 ./ M(large)) .* (m(large).^(-q)) .* (-expm1(-2 * q * al)) ./ (-expm1(-2 * al));
    end
end

function v = svec_sym(A, iu, is_off)
    % Isometric vectorization of real symmetric matrix (||svec(A)||_2 = ||A||_F).
    v = A(iu);
    v(is_off) = sqrt(2) * v(is_off);
end

function A = smat_sym(v, n, iu, is_off)
    % Inverse of svec_sym.
    A = zeros(n);
    w = v;
    w(is_off) = w(is_off) / sqrt(2);
    A(iu) = w;
    A = A + triu(A, 1)';
end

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

function [X, nag_it, r_feas, r_grad, nag_res] = run_nag(Q, C_op, q, M_ub, tau, mu, tol, max_it, use_grad_restart)
    if nargin < 9, use_grad_restart = true; end
    n = size(Q, 1);
    normQ = norm(Q, 'fro');
    M_tau = tau^(-q - 1) * M_ub;
    alpha = 1 / (1 + M_tau);
    beta = (sqrt(1 + M_tau) - 1) / (sqrt(1 + M_tau) + 1);
    tau_mu_I = (tau * mu) * eye(n);

    X = Q;
    Y = Q;
    S = zeros(n);
    W = zeros(n);
    nag_it = 0;
    nag_res = nan;
    r_feas = 0;
    r_grad = 0;
    for it = 1:max_it
        [V, E] = eig(Y); e = real(diag(E));
        Ymq = V * diag(e.^(-q)) * V'; Ymq = 0.5 * (Ymq + Ymq');
        GY = Q + C_op(Ymq); GY = 0.5 * (GY + GY');
        Xnew = (1 - alpha) * Y + alpha * GY; Xnew = 0.5 * (Xnew + Xnew');
        Snew = (1 - alpha) * W + alpha * Ymq; Snew = 0.5 * (Snew + Snew');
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
        gdot = sum(sum((W - Ymq) .* (Xnew - X)));
        Ycand = Xnew + beta * (Xnew - X); Ycand = 0.5 * (Ycand + Ycand');
        Wcand = Snew + beta * (Snew - S); Wcand = 0.5 * (Wcand + Wcand');
        % Strict interior feasibility check & exact B-free gradient restart test
        [~, flag] = chol(Ycand - tau_mu_I);
        if flag ~= 0
            Y = Xnew;
            W = Snew;
            r_feas = r_feas + 1;
        elseif use_grad_restart && gdot > 0
            Y = Xnew;
            W = Snew;
            r_grad = r_grad + 1;
        else
            Y = Ycand;
            W = Wcand;
        end
        X = Xnew;
        S = Snew;
    end
end

function [X, aa_it, r_sg, aa_res] = run_anderson_relaxed(Q, C_op, q, M_ub, tol, max_it, m_aa)
    % Anderson acceleration (Walker & Ni, 2011) on the relaxed map R(X)
    % with SPD Cholesky safeguard.
    n = size(Q, 1);
    iu = find(triu(true(n)));
    [ri, ci] = ind2sub([n, n], iu);
    is_off = ri ~= ci;
    dim = numel(iu);
    rho = M_ub / (M_ub + 2);
    normQ = norm(Q, 'fro');

    X = Q;
    dR = zeros(dim, 0);
    dF = zeros(dim, 0);
    has_prev = false;
    r_prev = [];
    f_prev = [];
    aa_it = 0;
    r_sg = 0;
    aa_res = nan;

    for it = 1:max_it
        [V, E] = eig(X); e = real(diag(E));
        GX = Q + C_op(V * diag(e.^(-q)) * V'); GX = 0.5 * (GX + GX');
        aa_res = norm(X - GX, 'fro') / (norm(X, 'fro') + normQ);
        if aa_res < tol
            aa_it = it - 1;
            break;
        end
        RX = rho * X + (1 - rho) * GX; RX = 0.5 * (RX + RX');
        rk = svec_sym(RX, iu, is_off);
        fk = rk - svec_sym(X, iu, is_off);

        if has_prev
            if size(dF, 2) == m_aa
                dF(:, 1) = [];
                dR(:, 1) = [];
            end
            dF(:, end + 1) = fk - f_prev; %#ok<AGROW>
            dR(:, end + 1) = rk - r_prev; %#ok<AGROW>
        end

        if size(dF, 2) >= 1
            [Qqr, Rqr] = qr(dF, 0);
            if rcond(Rqr) > 1e-14
                gamma = Rqr \ (Qqr' * fk);
                xcand = rk - dR * gamma;
                Xcand = smat_sym(xcand, n, iu, is_off);
                [~, flag] = chol(Xcand);
                if flag == 0
                    X = Xcand;
                else
                    X = RX;
                    dF = zeros(dim, 0);
                    dR = zeros(dim, 0);
                    r_sg = r_sg + 1;
                    has_prev = false;
                    continue;
                end
            else
                X = RX;
                dF = zeros(dim, 0);
                dR = zeros(dim, 0);
                r_sg = r_sg + 1;
                has_prev = false;
                continue;
            end
        else
            X = RX;
        end
        r_prev = rk;
        f_prev = fk;
        has_prev = true;
    end
end

function [X, gm_it, total_inner, total_mv, gm_res, step_hist] = run_newton_gmres(Q, C_op, q, tol, c1, max_it, X0)
    % Unpreconditioned Jacobian-free Newton-GMRES for (I + C*G)(Delta) = -F(X).
    n = size(Q, 1);
    iu = find(triu(true(n)));
    [ri, ci] = ind2sub([n, n], iu);
    is_off = ri ~= ci;
    normQ = norm(Q, 'fro');
    if nargin < 7
        X = Q;
    else
        X = X0;
    end
    gm_it = 0;
    total_inner = 0;
    total_mv = 0;
    gm_res = nan;
    step_hist = [];
    V = [];
    Gmat = [];
    mv_count = 0;

    function y = jvp(v)
        mv_count = mv_count + 1;
        H = smat_sym(v, n, iu, is_off);
        GH = V * (Gmat .* (V' * H * V)) * V';
        JH = H + C_op(GH); JH = 0.5 * (JH + JH');
        y = svec_sym(JH, iu, is_off);
    end

    for it = 1:max_it
        [V, E] = eig(X); e = real(diag(E));
        FX = X - Q - C_op(V * diag(e.^(-q)) * V'); FX = 0.5 * (FX + FX');
        normFX = norm(FX, 'fro');
        gm_res = normFX / (norm(X, 'fro') + normQ);
        if gm_res < tol
            gm_it = it - 1;
            break;
        end
        Gmat = eval_gq_matrix(e, q);
        zeta_j = min(1e-2, 0.1 * gm_res);
        b_vec = -svec_sym(FX, iu, is_off);
        mv_count = 0;
        [dv, flag_gm, ~, iter_gm] = gmres(@jvp, b_vec, [], zeta_j, 150);
        assert(flag_gm == 0, sprintf('GMRES did not converge for n=%d, it=%d (flag=%d)', n, it, flag_gm));
        total_inner = total_inner + iter_gm(2);
        total_mv = total_mv + mv_count;
        Delta = smat_sym(dv, n, iu, is_off);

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
        assert(accepted, sprintf('Newton-GMRES Armijo failed for n=%d, it=%d', n, it));
    end
end

function [X, nw_it, total_cg, nw_res, step_hist] = run_gpcg_newton(Q, C_op, q, tol, c1, max_it, X0)
    n = size(Q, 1);
    normQ = norm(Q, 'fro');
    if nargin < 7
        X = Q;
    else
        X = X0;
    end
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
        Gmat = eval_gq_matrix(e, q);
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
        cg_conv = false;
        for cg = 1:150
            w_cg = p + C_op(q_cg); w_cg = 0.5 * (w_cg + w_cg');
            a_cg = rz / sum(sum(q_cg .* w_cg));
            Delta = Delta + a_cg * p;
            z = z - a_cg * w_cg;
            total_cg = total_cg + 1;
            if norm(z, 'fro') <= cg_tol
                cg_conv = true;
                break;
            end
            r_cg = G_op(z);
            rz_new = sum(sum(r_cg .* z));
            b_cg = rz_new / rz;
            p = z + b_cg * p;
            q_cg = r_cg + b_cg * q_cg;
            rz = rz_new;
        end
        assert(cg_conv, sprintf('G-PCG did not converge for n=%d, it=%d', n, it));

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
