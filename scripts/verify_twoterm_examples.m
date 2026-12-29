%% verify_twoterm_examples.m
% Self-contained MATLAB R2026b (+ Symbolic Math Toolbox) verification of:
%   Part A (Sec. 6.1, Fig. 1(a)): All 21 archived three-solution Q = I_n
%          candidate triples stored in scripts/fig1a_candidates.mat.
%   Part B (Sec. 6.2, Table 1): All 12 two-term exponent pairs refined at
%          85-digit variable precision (scalar vpa + damped Newton).
%   Part C (Sec. 6.2, Fig. 2(b)): 90-digit rank-one determinant log-slopes
%          at lambda in {10^10, 10^12} with alpha = 1/2.
%   Part D (Sec. 6.4): 2x2 common-exponent disjoint interval proof (exact
%          sym) and 80-digit vpa ordinary vs. relaxed iteration check
%          confirming res(X_j) < 1e-12 first occurs at j = 101.
%
% Run from the repository root (or simax/):
%   matlab -batch "run('scripts/verify_twoterm_examples.m')"

script_dir = fileparts(mfilename('fullpath'));
old_d = digits(85);
cleanupObj = onCleanup(@() digits(old_d));

fprintf('=== Part A: 21 archived Fig. 1(a) three-solution candidates ===\n');
verify_fig1a_candidates(script_dir);

fprintf('\n=== Part B: Table 1 (12 exponent pairs, 85-digit vpa) ===\n');
verify_table1_pairs();

fprintf('\n=== Part C: 90-digit rank-one determinant log-slopes ===\n');
verify_rank1_slopes_90dps();

fprintf('\n=== Part D: 2x2 common-exponent oscillation & step-101 relaxation ===\n');
verify_relaxation_2x2();

fprintf('\nALL TWO-TERM AND CANDIDATE VERIFICATION ASSERTIONS PASSED (MATLAB R2026b).\n');

%% Part A: Fig. 1(a) 21 archived candidate triples
function verify_fig1a_candidates(script_dir)
    mat_path = fullfile(script_dir, 'fig1a_candidates.mat');
    if ~isfile(mat_path)
        mat_path = fullfile(fileparts(script_dir), 'data', 'fig1a_candidates.mat');
    end
    assert(isfile(mat_path), 'Missing fig1a_candidates.mat (expected in scripts/ or data/)');
    S = load(mat_path, 'candidates');
    cands = S.candidates;
    n_cands = numel(cands);
    assert(n_cands == 21, sprintf('Expected 21 candidates, got %d', n_cands));

    % Reference minimum norms plotted in scripts/plot_theorems_nme.m
    q_ref = [1.25, 1.5, 2.0, 3.0, 4.0];
    a_ref = [6.9291763353166465, 3.2237959825020526, 2.000202556960021, ...
             1.2990783117638887, 1.0406070378828465];

    qs = zeros(n_cands, 1);
    ns = zeros(n_cands, 1);
    norms = zeros(n_cands, 1);
    ratios = zeros(n_cands, 1);
    max_res_all = 0;

    for idx = 1:n_cands
        if iscell(cands)
            rec = cands{idx};
        else
            rec = cands(idx);
        end
        q = double(rec.q);
        n = round(double(rec.n));
        A = double(rec.A);
        Xs = double(rec.Xs);
        norm_rec = double(rec.norm2_A);

        assert(isequal(size(A), [n, n]), 'Shape mismatch for A');
        assert(size(Xs, 1) >= 3 && size(Xs, 2) == n && size(Xs, 3) == n, 'Shape mismatch for Xs');
        nrmA = norm(A, 2);
        assert(abs(nrmA - norm_rec) <= 1e-12 * norm_rec, 'norm2_A mismatch');

        n_sols = size(Xs, 1);
        res_vals = zeros(n_sols, 1);
        for s_i = 1:n_sols
            X = squeeze(Xs(s_i, :, :));
            assert(norm(X - X', 'fro') <= 1e-12 * norm(X, 'fro'), 'Non-Hermitian candidate');
            [V, E] = eig(0.5 * (X + X'));
            ev = real(diag(E));
            assert(min(ev) > 0, 'Candidate outside H_n^+');
            F = X - eye(n) - A' * (V * diag(ev.^(-q)) * V') * A;
            res_vals(s_i) = norm(F, 'fro') / norm(X, 'fro');
        end
        assert(max(res_vals) < 1e-11, sprintf('Candidate residual too large: %.2e', max(res_vals)));

        min_sep = inf;
        for i1 = 1:(n_sols - 1)
            X1 = squeeze(Xs(i1, :, :));
            for i2 = (i1 + 1):n_sols
                X2 = squeeze(Xs(i2, :, :));
                sep = norm(X1 - X2, 'fro') / max(norm(X1, 'fro'), norm(X2, 'fro'));
                min_sep = min(min_sep, sep);
            end
        end
        assert(min_sep > 1e-6, sprintf('Candidates not separated: %.2e', min_sep));

        cstar = sqrt(q^q / (q - 1)^(q + 1));
        assert(nrmA > cstar, sprintf('Candidate at or below c_*(q): %.10f <= %.10f', nrmA, cstar));

        qs(idx) = q;
        ns(idx) = n;
        norms(idx) = nrmA;
        ratios(idx) = nrmA / cstar;
        max_res_all = max(max_res_all, max(res_vals));
    end

    uqs = sort(unique(qs));
    assert(isequal(uqs(:)', q_ref), 'Unexpected exponent set in candidates');
    for k = 1:numel(q_ref)
        mask = (qs == q_ref(k));
        min_a = min(norms(mask));
        assert(abs(min_a - a_ref(k)) <= 1e-12 * a_ref(k), ...
            sprintf('a_hits mismatch at q=%.2f: %.15f vs %.15f', q_ref(k), min_a, a_ref(k)));
        fprintf('  q=%4.2f: min ||A||_2 = %.15f, ratio = %.6f\n', ...
            q_ref(k), min_a, min(ratios(mask)));
    end
    [min_rat, min_idx] = min(ratios);
    fprintf('  Checked %d groups, max residual = %.2e, smallest ratio = %.6f (q=%g, n=%d)\n', ...
        n_cands, max_res_all, min_rat, qs(min_idx), ns(min_idx));
    assert(abs(min_rat - 1.000027) < 1e-5, 'Smallest ratio mismatch');
end

%% Part B: Table 1 (12 exponent pairs at 85-digit scalar vpa)
function verify_table1_pairs()
    digits(85);
    pairs = {
        '0.5', '1.25';
        '0.5', '1.5';
        '0.5', '2';
        '0.5', '3';
        '1',   '1.25';
        '1',   '1.5';
        '1',   '2';
        '1',   '3';
        '1.5', '2';
        '1.5', '3';
        '2',   '2.5';
        '2',   '3';
    };
    cand_lams = {'50', '200', '1e3', '1e4', '1e5', '1e6', '1e8', '1e10', '1e12', '1e13', '1e14'};
    fprintf('  %-12s %8s %8s %-34s %10s\n', '(q1, q2)', 'lam', 'min(Q)', 'det DF(X_j) (j=1,2,3)', 'max_res');
    for ip = 1:size(pairs, 1)
        q1_s = pairs{ip, 1};
        q2_s = pairs{ip, 2};
        [lam_s, minQ_d, dets_d, max_res_d] = certify_pair_vpa(q1_s, q2_s, cand_lams);
        fprintf('  (%4s, %4s) %8s %8.3f [%+8.4f, %+8.4f, %+8.4f] %10.2e\n', ...
            q1_s, q2_s, lam_s, minQ_d, dets_d(1), dets_d(2), dets_d(3), max_res_d);
        assert(max_res_d < 1e-50, sprintf('Pair (%s,%s) max_res too large: %.2e', q1_s, q2_s, max_res_d));
        assert(isequal(sort(sign(dets_d)), [-1, 1, 1]), ...
            sprintf('Pair (%s,%s) det signs mismatch', q1_s, q2_s));
    end
end

function [lam_s, minQ_d, dets_d, max_res_d] = certify_pair_vpa(q1_s, q2_s, cand_lams)
    q1 = vpa(q1_s);
    q2 = vpa(q2_s);
    one = vpa(1);
    two = vpa(2);
    half = vpa('0.5');
    e1 = q1; if logical(e1 < one), e1 = one; end
    e2 = q2;
    alpha = vpa('0.94');
    sq2 = sqrt(two);

    found = false;
    for il = 1:numel(cand_lams)
        lam_s = cand_lams{il};
        lam = vpa(lam_s);
        u1 = lam^(e1 / two); u2 = one;
        v1 = lam^(e2 / two); v2 = one;
        a1_1 = lam^(-q1 / two) * u1; a1_2 = u2;
        b1_1 = lam^(-half) * u1;     b1_2 = u2;
        a2_1 = lam^(-q2 / two) * v1; a2_2 = v2;
        b2_1 = lam^(-half) * v1;     b2_2 = v2;
        n1 = (a1_1^2 + a1_2^2) * (b1_1^2 + b1_2^2);
        n2 = (a2_1^2 + a2_2^2) * (b2_1^2 + b2_2^2);
        eps_v = vpa('1e-4') / (lam^q2);
        c1 = alpha / sqrt(n1);
        c2 = alpha / sqrt(n2);

        A1a = c1 * u1 * u1 + eps_v; A1b = c1 * u1 * u2; A1c = c1 * u2 * u2 + eps_v;
        A2a = c2 * v1 * v1 + eps_v; A2b = c2 * v1 * v2; A2c = c2 * v2 * v2 + eps_v;

        % S = A1*diag(lam^-q1, 1)*A1 + A2*diag(lam^-q2, 1)*A2
        l1q1 = lam^(-q1); l1q2 = lam^(-q2);
        Sa = l1q1 * A1a^2 + A1b^2 + l1q2 * A2a^2 + A2b^2;
        Sb = l1q1 * A1a * A1b + A1b * A1c + l1q2 * A2a * A2b + A2b * A2c;
        Sc = l1q1 * A1b^2 + A1c^2 + l1q2 * A2b^2 + A2c^2;

        % D^{-1/2} * S * D^{-1/2}
        isl = one / sqrt(lam);
        [wC1] = sym2_eig_scalar(Sa / lam, Sb * isl, Sc);
        if logical(wC1 >= vpa('0.98'))
            sc = sqrt(vpa('0.97') / wC1);
            A1a = sc * A1a; A1b = sc * A1b; A1c = sc * A1c;
            A2a = sc * A2a; A2b = sc * A2b; A2c = sc * A2c;
            sc2 = sc * sc;
            Sa = sc2 * Sa; Sb = sc2 * Sb; Sc = sc2 * Sc;
        end

        Qa = lam - Sa; Qb = -Sb; Qc = one - Sc;
        [~, lminQ] = sym2_eig_scalar(Qa, Qb, Qc);
        [~, lminA1] = sym2_eig_scalar(A1a, A1b, A1c);
        [~, lminA2] = sym2_eig_scalar(A2a, A2b, A2c);
        if logical(lminQ <= 0 || lminA1 <= 0 || lminA2 <= 0)
            continue;
        end
        J0 = frechet_3x3_scalar(lam, vpa(0), one, A1a, A1b, A1c, A2a, A2b, A2c, q1, q2, sq2);
        det0 = det3_scalar(J0);
        if logical(det0 < vpa('-0.5'))
            found = true;
            break;
        end
    end
    assert(found, sprintf('Could not achieve det(J0) < -0.5 for (%s,%s)', q1_s, q2_s));
    minQ_d = double(lminQ);

    % Select trial direction from double-precision eigenvector of J0
    J0_dbl = double(J0);
    [eV, eD] = eig(J0_dbl);
    [~, min_i] = min(real(diag(eD)));
    vneg = real(eV(:, min_i));
    vneg = vneg / norm(vneg);
    Ha = vpa(vneg(1));
    Hc = vpa(vneg(2));
    Hb = vpa(vneg(3)) / sq2;

    % Z = D^{-1/2} * Hdir * D^{-1/2}
    s_lam = sqrt(lam);
    is_lam = one / s_lam;
    [wz1, wz2, cz1, sz1] = sym2_eig_scalar(Ha / lam, Hb * is_lam, Hc);
    mabs = abs(wz1); if logical(abs(wz2) > mabs), mabs = abs(wz2); end
    wz1 = wz1 / mabs; wz2 = wz2 / mabs;

    % Store found solutions as rows [Xa, Xb, Xc]
    sols = [lam, vpa(0), one];
    dets_d = double(det0);
    [ra0, rb0, rc0] = residual_scalar(lam, vpa(0), one, A1a, A1b, A1c, A2a, A2b, A2c, Qa, Qb, Qc, q1, q2);
    nQ = sqrt(Qa^2 + two * Qb^2 + Qc^2);
    nD = sqrt(lam^2 + one);
    res0 = double(sqrt(ra0^2 + two * rb0^2 + rc0^2) / (nD + nQ));
    assert(res0 < 1e-40);
    max_res_d = res0;

    steps = [0.05, 0.15, 0.4, 0.8, 1.5, 3.0, 6.0];
    sgns = [-1, 1];
    for isg = 1:2
        for ist = 1:numel(steps)
            if size(sols, 1) >= 3, break; end
            st = vpa(sgns(isg) * steps(ist));
            e_1 = exp(st * wz1); e_2 = exp(st * wz2);
            Ea = cz1^2 * e_1 + sz1^2 * e_2;
            Eb = cz1 * sz1 * (e_1 - e_2);
            Ec = sz1^2 * e_1 + cz1^2 * e_2;
            Xi_a = lam * Ea; Xi_b = s_lam * Eb; Xi_c = Ec;
            [sols, dets_d, max_res_d] = try_candidate(Xi_a, Xi_b, Xi_c, sols, dets_d, max_res_d, ...
                A1a, A1b, A1c, A2a, A2b, A2c, Qa, Qb, Qc, q1, q2, is_lam, nQ, sq2);
        end
    end

    if size(sols, 1) < 3
        [Qp1a, Qp1b, Qp1c] = matpow2_scalar(Qa, Qb, Qc, -q1);
        [Qp2a, Qp2b, Qp2c] = matpow2_scalar(Qa, Qb, Qc, -q2);
        [T1a, T1b, T1c] = conj_sym2(A1a, A1b, A1c, Qp1a, Qp1b, Qp1c);
        [T2a, T2b, T2c] = conj_sym2(A2a, A2b, A2c, Qp2a, Qp2b, Qp2c);
        fallback = [
            vpa('1.001') * Qa, vpa('1.001') * Qb, vpa('1.001') * Qc;
            Qa + T1a + T2a,    Qb + T1b + T2b,    Qc + T1c + T2c;
            half * lam,        vpa(0),            half;
            two * lam,         vpa(0),            two;
        ];
        for ifb = 1:4
            if size(sols, 1) >= 3, break; end
            [sols, dets_d, max_res_d] = try_candidate(fallback(ifb,1), fallback(ifb,2), fallback(ifb,3), ...
                sols, dets_d, max_res_d, A1a, A1b, A1c, A2a, A2b, A2c, Qa, Qb, Qc, q1, q2, is_lam, nQ, sq2);
        end
    end
    assert(size(sols, 1) >= 3, sprintf('Found only %d solutions for (%s,%s)', size(sols,1), q1_s, q2_s));
end

function [sols, dets_d, max_res_d] = try_candidate(Xi_a, Xi_b, Xi_c, sols, dets_d, max_res_d, ...
    A1a, A1b, A1c, A2a, A2b, A2c, Qa, Qb, Qc, q1, q2, is_lam, nQ, sq2)
    [Xa, Xb, Xc, rel_res, detJ, lminX] = newton_refine_scalar( ...
        Xi_a, Xi_b, Xi_c, A1a, A1b, A1c, A2a, A2b, A2c, Qa, Qb, Qc, q1, q2, is_lam, nQ, sq2);
    if logical(rel_res < vpa('1e-40') && lminX > 0)
        distinct = true;
        for j = 1:size(sols, 1)
            da = (Xa - sols(j,1)) * is_lam^2;
            db = (Xb - sols(j,2)) * is_lam;
            dc = (Xc - sols(j,3));
            dn = sqrt(da^2 + vpa(2) * db^2 + dc^2);
            if logical(dn <= vpa('1e-4'))
                distinct = false;
                break;
            end
        end
        if distinct
            sols = [sols; Xa, Xb, Xc];
            dets_d(end + 1) = double(detJ);
            max_res_d = max(max_res_d, double(rel_res));
        end
    end
end

function [Xa, Xb, Xc, rel_res, detJ, lminX] = newton_refine_scalar( ...
    Xi_a, Xi_b, Xi_c, A1a, A1b, A1c, A2a, A2b, A2c, Qa, Qb, Qc, q1, q2, is_lam, nQ, sq2)
    two = vpa(2);
    one = vpa(1);
    Xa = Xi_a; Xb = Xi_b; Xc = Xi_c;
    is_lam2 = is_lam * is_lam;
    for it = 1:45
        [Ra, Rb, Rc] = residual_scalar(Xa, Xb, Xc, A1a, A1b, A1c, A2a, A2b, A2c, Qa, Qb, Qc, q1, q2);
        nR = sqrt(Ra^2 + two * Rb^2 + Rc^2);
        nX = sqrt(Xa^2 + two * Xb^2 + Xc^2);
        if logical(nR / (nX + nQ) < vpa('1e-55'))
            break;
        end
        pR = sqrt((Ra * is_lam2)^2 + two * (Rb * is_lam)^2 + Rc^2);
        J = frechet_3x3_scalar(Xa, Xb, Xc, A1a, A1b, A1c, A2a, A2b, A2c, q1, q2, sq2);
        rhs = [-Ra; -Rc; -Rb * sq2];
        dx = solve3_scalar(J, rhs);
        if isempty(dx)
            break;
        end
        Ha = dx(1); Hc = dx(2); Hb = dx(3) / sq2;

        alpha = one;
        accepted = false;
        for ls = 1:30
            Xna = Xa + alpha * Ha; Xnb = Xb + alpha * Hb; Xnc = Xc + alpha * Hc;
            [~, lmin_n] = sym2_eig_scalar(Xna, Xnb, Xnc);
            if logical(lmin_n > 0)
                [Rna, Rnb, Rnc] = residual_scalar(Xna, Xnb, Xnc, A1a, A1b, A1c, A2a, A2b, A2c, Qa, Qb, Qc, q1, q2);
                pRn = sqrt((Rna * is_lam2)^2 + two * (Rnb * is_lam)^2 + Rnc^2);
                if logical(pRn < pR * (one - vpa('1e-4') * alpha) || pRn < vpa('1e-55'))
                    Xa = Xna; Xb = Xnb; Xc = Xnc;
                    accepted = true;
                    break;
                end
            end
            alpha = alpha / two;
        end
        if ~accepted
            break;
        end
    end
    [Ra, Rb, Rc] = residual_scalar(Xa, Xb, Xc, A1a, A1b, A1c, A2a, A2b, A2c, Qa, Qb, Qc, q1, q2);
    rel_res = sqrt(Ra^2 + two * Rb^2 + Rc^2) / (sqrt(Xa^2 + two * Xb^2 + Xc^2) + nQ);
    J = frechet_3x3_scalar(Xa, Xb, Xc, A1a, A1b, A1c, A2a, A2b, A2c, q1, q2, sq2);
    detJ = det3_scalar(J);
    [~, lminX] = sym2_eig_scalar(Xa, Xb, Xc);
end

function [l1, l2, c1, s1] = sym2_eig_scalar(a, b, c)
    two = vpa(2);
    tr2 = (a + c) / two;
    diff = (a - c) / two;
    disc = sqrt(diff * diff + b * b);
    l1 = tr2 + disc;
    l2 = tr2 - disc;
    if logical(disc == 0)
        c1 = vpa(1); s1 = vpa(0); return;
    end
    if logical(diff >= 0)
        vx = diff + disc; vy = b;
    else
        vx = b; vy = disc - diff;
    end
    nrm = sqrt(vx * vx + vy * vy);
    c1 = vx / nrm; s1 = vy / nrm;
end

function [Pa, Pb, Pc] = matpow2_scalar(a, b, c, p)
    [l1, l2, c1, s1] = sym2_eig_scalar(a, b, c);
    p1 = l1^p; p2 = l2^p;
    Pa = c1^2 * p1 + s1^2 * p2;
    Pb = c1 * s1 * (p1 - p2);
    Pc = s1^2 * p1 + c1^2 * p2;
end

function [Ta, Tb, Tc] = conj_sym2(Aa, Ab, Ac, Ma, Mb, Mc)
    % Symmetric A * M * A for 2x2 symmetric A and M
    X11 = Aa * Ma + Ab * Mb; X12 = Aa * Mb + Ab * Mc;
    X21 = Ab * Ma + Ac * Mb; X22 = Ab * Mb + Ac * Mc;
    Ta = X11 * Aa + X12 * Ab;
    Tb = X11 * Ab + X12 * Ac;
    Tc = X21 * Ab + X22 * Ac;
end

function [Ra, Rb, Rc] = residual_scalar(Xa, Xb, Xc, A1a, A1b, A1c, A2a, A2b, A2c, Qa, Qb, Qc, q1, q2)
    [l1, l2, c1, s1] = sym2_eig_scalar(Xa, Xb, Xc);
    p1_1 = l1^(-q1); p2_1 = l2^(-q1);
    p1_2 = l1^(-q2); p2_2 = l2^(-q2);
    c2 = c1^2; s2 = s1^2; cs = c1 * s1;
    M1a = c2 * p1_1 + s2 * p2_1; M1b = cs * (p1_1 - p2_1); M1c = s2 * p1_1 + c2 * p2_1;
    M2a = c2 * p1_2 + s2 * p2_2; M2b = cs * (p1_2 - p2_2); M2c = s2 * p1_2 + c2 * p2_2;
    [T1a, T1b, T1c] = conj_sym2(A1a, A1b, A1c, M1a, M1b, M1c);
    [T2a, T2b, T2c] = conj_sym2(A2a, A2b, A2c, M2a, M2b, M2c);
    Ra = Xa - T1a - T2a - Qa;
    Rb = Xb - T1b - T2b - Qb;
    Rc = Xc - T1c - T2c - Qc;
end

function J = frechet_3x3_scalar(Xa, Xb, Xc, A1a, A1b, A1c, A2a, A2b, A2c, q1, q2, sq2)
    [l1, l2, c1, s1] = sym2_eig_scalar(Xa, Xb, Xc);
    p1_1 = l1^(-q1); p2_1 = l2^(-q1);
    p1_2 = l1^(-q2); p2_2 = l2^(-q2);
    g11_1 = q1 * p1_1 / l1; g22_1 = q1 * p2_1 / l2;
    g11_2 = q2 * p1_2 / l1; g22_2 = q2 * p2_2 / l2;
    dl = l2 - l1;
    maxl = l1; if logical(l2 > maxl), maxl = l2; end
    if logical(abs(dl) < vpa('1e-60') * maxl)
        g12_1 = g11_1; g12_2 = g11_2;
    else
        g12_1 = (p1_1 - p2_1) / dl; g12_2 = (p1_2 - p2_2) / dl;
    end
    zero = vpa(0); one = vpa(1); invsq2 = one / sq2;
    E_a = [one, zero, zero];
    E_b = [zero, zero, invsq2];
    E_c = [zero, one, zero];
    c2 = c1^2; s2 = s1^2; cs = c1 * s1;
    J = vpa(zeros(3, 3));
    for col = 1:3
        ea = E_a(col); eb = E_b(col); ec = E_c(col);
        % Ht = V^T * E * V
        ht11 = c2 * ea + vpa(2) * cs * eb + s2 * ec;
        ht12 = -cs * ea + (c2 - s2) * eb + cs * ec;
        ht22 = s2 * ea - vpa(2) * cs * eb + c2 * ec;
        % Term 1
        k11 = g11_1 * ht11; k12 = g12_1 * ht12; k22 = g22_1 * ht22;
        ga = c2 * k11 - vpa(2) * cs * k12 + s2 * k22;
        gb = cs * (k11 - k22) + (c2 - s2) * k12;
        gc = s2 * k11 + vpa(2) * cs * k12 + c2 * k22;
        [T1a, T1b, T1c] = conj_sym2(A1a, A1b, A1c, ga, gb, gc);
        % Term 2
        k11 = g11_2 * ht11; k12 = g12_2 * ht12; k22 = g22_2 * ht22;
        ga = c2 * k11 - vpa(2) * cs * k12 + s2 * k22;
        gb = cs * (k11 - k22) + (c2 - s2) * k12;
        gc = s2 * k11 + vpa(2) * cs * k12 + c2 * k22;
        [T2a, T2b, T2c] = conj_sym2(A2a, A2b, A2c, ga, gb, gc);
        J(1, col) = ea + T1a + T2a;
        J(2, col) = ec + T1c + T2c;
        J(3, col) = sq2 * (eb + T1b + T2b);
    end
end

function d = det3_scalar(J)
    d = J(1,1) * (J(2,2)*J(3,3) - J(2,3)*J(3,2)) ...
      - J(1,2) * (J(2,1)*J(3,3) - J(2,3)*J(3,1)) ...
      + J(1,3) * (J(2,1)*J(3,2) - J(2,2)*J(3,1));
end

function x = solve3_scalar(J, b)
    d = det3_scalar(J);
    if logical(d == 0)
        x = [];
        return;
    end
    x1 = det3_scalar([b, J(:,2), J(:,3)]) / d;
    x2 = det3_scalar([J(:,1), b, J(:,3)]) / d;
    x3 = det3_scalar([J(:,1), J(:,2), b]) / d;
    x = [x1; x2; x3];
end

%% Part C: 90-digit rank-one determinant log-slopes
function verify_rank1_slopes_90dps()
    old_d = digits(90);
    cleanup = onCleanup(@() digits(old_d));
    pairs = {
        '0.5', '2', 0.5002, 0.5;
        '1',   '2', 0.5002, 0.5;
        '1',   '3', 1.0000, 1.0;
        '2',   '3', 0.5001, 0.5;
    };
    lam1 = vpa('1e10');
    lam2 = vpa('1e12');
    log100 = log(vpa(100));
    for k = 1:size(pairs, 1)
        q1_s = pairs{k, 1}; q2_s = pairs{k, 2};
        expected_4dp = pairs{k, 3};
        nu_th = pairs{k, 4};
        J1 = rank1_det_vpa(q1_s, q2_s, lam1);
        J2 = rank1_det_vpa(q1_s, q2_s, lam2);
        assert(logical(J1 < 0 && J2 < 0), 'Expected negative determinants');
        slope = log(abs(J2 / J1)) / log100;
        slope_d = double(slope);
        fprintf('  q=(%s, %s): slope = %.9f (rounded %.4f, theory %.1f)\n', ...
            q1_s, q2_s, slope_d, round(slope_d, 4), nu_th);
        assert(abs(round(slope_d, 4) - expected_4dp) < 1e-12, ...
            sprintf('Slope mismatch for (%s,%s): %.6f vs %.4f', q1_s, q2_s, slope_d, expected_4dp));
    end
end

function val = rank1_det_vpa(q1_s, q2_s, lam)
    q = [vpa(q1_s), vpa(q2_s)];
    one = vpa(1); two = vpa(2); quarter = vpa('0.25');
    e = [q(1), q(2)];
    if logical(e(1) < one), e(1) = one; end
    if logical(e(2) < one), e(2) = one; end
    d = [lam^((e(1) - q(1))/two), lam^((e(2) - q(2))/two)];
    r = [lam^((e(1) - one)/two), lam^((e(2) - one)/two)];
    t = log(lam) / two;
    st = sinh(t);
    w = [sinh(q(1)*t)/st, sinh(q(2)*t)/st];
    N = vpa(zeros(2, 2));
    for i = 1:2
        for j = 1:2
            z = d(i) * r(j);
            N(i, j) = quarter * (q(i) * (z*z + one) + two * w(i) * z) / ((one + d(i)^2) * (one + r(i)^2));
        end
    end
    val = (one + N(1,1)) * (one + N(2,2)) - N(1,2) * N(2,1);
end

%% Part D: 2x2 common-exponent oscillation & step-101 relaxation
function verify_relaxation_2x2()
    % Exact rational disjoint interval check
    h_sym = @(t) 4 * (sym(4)/5 / (1 + sym(8)/5 * t)^3 + sym(1)/5 / (1 + sym(2)/5 * t)^3);
    h0 = h_sym(sym(0));
    h15 = h_sym(sym(1)/5);
    h2 = h_sym(sym(2));
    h4 = h_sym(sym(4));
    assert(logical(h0 == 4 && h15 > 2 && h2 < sym(1)/5 && h4 > 0), 'Disjoint interval check failed');
    fprintf('  Exact sym: h(0)=%s, h(1/5)=%s (>2), h(2)=%s (<1/5), h(4)=%s (>0)\n', ...
        char(h0), char(h15), char(h2), char(h4));

    % 80-digit vpa matrix vs scalar iterations for j = 0..200
    old_d = digits(80);
    cleanup = onCleanup(@() digits(old_d));
    one = vpa(1); zero = vpa(0);
    M = vpa(408) / vpa(25);
    rho_rel = M / (M + vpa(2)); % 204/229
    f45 = vpa(4) / vpa(5);
    f15 = vpa(1) / vpa(5);
    f85 = vpa(8) / vpa(5);
    f25 = vpa(2) / vpa(5);
    sq2 = sqrt(vpa(2));
    % Eigenbasis of U + V = [[1,0],[0,0]] + v*v^T with v = [3/5, 4/5]^T
    Ua = one; Ub = zero; Uc = zero;
    Va = vpa(9)/25; Vb = vpa(12)/25; Vc = vpa(16)/25;
    P1a = vpa(2); P1b = zero; P1c = zero;
    P2a = vpa(2)*Va; P2b = vpa(2)*Vb; P2c = vpa(2)*Vc;
    normQ = sq2;

    rhos = [zero, rho_rel];
    names = {'ordinary', 'relaxed'};
    for ir = 1:2
        rho = rhos(ir);
        t = zero;
        Xa = one; Xb = zero; Xc = one;
        first_hit = -1;
        res_100 = NaN; res_101 = NaN; res_200 = NaN;
        for j = 0:200
            % Matrix Y = I + P1*X^{-3}*P1 + P2*X^{-3}*P2
            [Ma, Mb, Mc] = matpow2_scalar(Xa, Xb, Xc, vpa(-3));
            [T1a, T1b, T1c] = conj_sym2(P1a, P1b, P1c, Ma, Mb, Mc);
            [T2a, T2b, T2c] = conj_sym2(P2a, P2b, P2c, Ma, Mb, Mc);
            Ya = one + T1a + T2a; Yb = T1b + T2b; Yc = one + T1c + T2c;

            % Scalar ht
            ht = vpa(4) * (f45 / (one + f85 * t)^3 + f15 / (one + f25 * t)^3);

            % Verify matrix vs scalar agreement < 1e-70
            dXa = Xa - (one + t * (Ua + Va));
            dXb = Xb - t * (Ub + Vb);
            dXc = Xc - (one + t * (Uc + Vc));
            dYa = Ya - (one + ht * (Ua + Va));
            dYb = Yb - ht * (Ub + Vb);
            dYc = Yc - (one + ht * (Uc + Vc));
            errX = sqrt(dXa^2 + vpa(2)*dXb^2 + dXc^2);
            errY = sqrt(dYa^2 + vpa(2)*dYb^2 + dYc^2);
            assert(logical(errX < vpa('1e-70') && errY < vpa('1e-70')), 'Matrix/scalar mismatch');

            nXY = sqrt((Xa - Ya)^2 + vpa(2)*(Xb - Yb)^2 + (Xc - Yc)^2);
            nX = sqrt(Xa^2 + vpa(2)*Xb^2 + Xc^2);
            res = double(nXY / (nX + normQ));
            if first_hit < 0 && res < 1e-12
                first_hit = j;
            end
            if j == 100, res_100 = res; end
            if j == 101, res_101 = res; end
            if j == 200, res_200 = res; end

            t = rho * t + (one - rho) * ht;
            Xa = rho * Xa + (one - rho) * Ya;
            Xb = rho * Xb + (one - rho) * Yb;
            Xc = rho * Xc + (one - rho) * Yc;
        end
        fprintf('  %-8s: first step < 1e-12 = %d (res[100]=%.3e, res[101]=%.3e, res[200]=%.3e)\n', ...
            names{ir}, first_hit, res_100, res_101, res_200);
        if ir == 1
            assert(first_hit < 0, 'Ordinary iteration unexpectedly converged');
        else
            assert(first_hit == 101, sprintf('Expected relaxed hit at 101, got %d', first_hit));
        end
    end
end
