%% verify_QeqI_highprec.m
% High-precision (150-digit vpa) verification for Q = I_2 multiplicity.
%
% Uses MATLAB R2026b Symbolic Math Toolbox (scalar vpa at 150 decimal digits)
% with exact Daleckii-Krein Newton acceleration to certify both the rank-1
% limit (all three distinct SPD solutions) and strictly SPD perturbations
% A_1, A_2 in S_2^+ where eps << (lam1/lam2)^{-(q2-1)} is far smaller than
% IEEE 754 double precision.
%
% Run from the repository root (or simax/):
%   matlab -batch "run('scripts/verify_QeqI_highprec.m')"

old_d = digits(150);
cleanupObj = onCleanup(@() digits(old_d));

fprintf('=== Part 1: Rank-1 Q = I_2 exact 3 SPD solutions (q1=0.5, q2=12) ===\n');
sols_rank1 = verify_rank1_three_solutions();

fprintf('\n=== Part 2: Strictly SPD perturbations A_1, A_2 in S_2^+ for Q = I_2 ===\n');
verify_strict_spd_perturbations(sols_rank1);

fprintf('\nALL HIGH-PRECISION Q=I_2 ASSERTIONS PASSED (MATLAB vpa, 150 digits).\n');

%% Local helpers (pure scalar vpa to avoid matrix dispatch overhead)
function [l1, l2, c1, s1] = sym2_eig(xa, xb, xd)
    tr = xa + xd;
    diff = xa - xd;
    disc = sqrt(diff*diff + 4*xb*xb);
    l1 = (tr + disc) / 2;
    l2 = (tr - disc) / 2;
    if logical(disc < vpa('1e-135'))
        c1 = vpa(1);
        s1 = vpa(0);
        return;
    end
    if logical(diff >= 0)
        x = diff + disc; y = 2*xb;
    else
        x = 2*xb; y = disc - diff;
    end
    nrm = sqrt(x*x + y*y);
    c1 = x / nrm;
    s1 = y / nrm;
end

function [s1v, s2v, N11, N12, N21, N22, lmin] = eval_rank1_state( ...
    xa, xb, xd, v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2)
    [l1, l2, c1, s1] = sym2_eig(xa, xb, xd);
    lmin = l2;
    w11 =  c1*v1a + s1*v1b;
    w12 = -s1*v1a + c1*v1b;
    w21 =  c1*v2a + s1*v2b;
    w22 = -s1*v2a + c1*v2b;

    p1_q1 = l1^(-q1); p2_q1 = l2^(-q1);
    p1_q2 = l1^(-q2); p2_q2 = l2^(-q2);

    s1v = b1sq * (p1_q1*w11^2 + p2_q1*w12^2);
    s2v = b2sq * (p1_q2*w21^2 + p2_q2*w22^2);

    if nargout > 2
        g11_1 = q1 * p1_q1 / l1;
        g22_1 = q1 * p2_q1 / l2;
        g11_2 = q2 * p1_q2 / l1;
        g22_2 = q2 * p2_q2 / l2;
        dl = l2 - l1;
        if logical(abs(dl) < vpa('1e-135'))
            g12_1 = g11_1;
            g12_2 = g11_2;
        else
            g12_1 = (p1_q1 - p2_q1) / dl;
            g12_2 = (p1_q2 - p2_q2) / dl;
        end
        N11 = b1sq * (g11_1*w11^4 + g22_1*w12^4 + 2*g12_1*w11^2*w12^2);
        N12 = b1sq * (g11_1*w11^2*w21^2 + g22_1*w12^2*w22^2 + 2*g12_1*w11*w12*w21*w22);
        N21 = b2sq * (g11_2*w21^2*w11^2 + g22_2*w22^2*w12^2 + 2*g12_2*w21*w22*w11*w12);
        N22 = b2sq * (g11_2*w21^4 + g22_2*w22^4 + 2*g12_2*w21^2*w22^2);
    end
end

function [u_star, xa, xb, xd] = solve_psi_newton(t, R1a, R1b, R1d, R2a, R2b, R2d, ...
    v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2, tol)
    ba = vpa(1) + t*R2a;
    bb = t*R2b;
    bd = vpa(1) + t*R2d;

    % Bracket u in [lo, hi] where f1(lo) < 0 < f1(hi)
    lo = vpa(0);
    s1_0 = eval_rank1_state(ba, bb, bd, v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2);
    if logical(s1_0 == 0)
        u_star = vpa(0); xa = ba; xb = bb; xd = bd; return;
    end
    hi = min(s1_0, vpa(2));
    if logical(hi <= 0), hi = vpa(1); end
    while true
        s1_h = eval_rank1_state(ba + hi*R1a, bb + hi*R1b, bd + hi*R1d, ...
            v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2);
        if logical(hi - s1_h > 0)
            break;
        end
        lo = hi;
        hi = hi * 2;
    end

    % Safeguarded 1D Newton (f1' = 1 + N11 > 1, monotone & quadratically convergent)
    u = (lo + hi) / 2;
    for k = 1:60
        xa = ba + u*R1a; xb = bb + u*R1b; xd = bd + u*R1d;
        [s1v, ~, N11] = eval_rank1_state(xa, xb, xd, v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2);
        f1 = u - s1v;
        if logical(abs(f1) <= tol * max(vpa(1), u))
            break;
        end
        if logical(f1 < 0)
            lo = u;
        else
            hi = u;
        end
        unew = u - f1 / (1 + N11);
        if logical(unew <= lo || unew >= hi)
            unew = (lo + hi) / 2;
        end
        u = unew;
    end
    u_star = u;
    xa = ba + u*R1a; xb = bb + u*R1b; xd = bd + u*R1d;
end

function [s1, s2, xa, xb, xd, rel_res, lmin] = refine_2d_newton( ...
    s1_0, s2_0, R1a, R1b, R1d, R2a, R2b, R2d, v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2)
    s1 = s1_0; s2 = s2_0;
    for k = 1:40
        xa = vpa(1) + s1*R1a + s2*R2a;
        xb = s1*R1b + s2*R2b;
        xd = vpa(1) + s1*R1d + s2*R2d;
        [s1v, s2v, N11, N12, N21, N22, lmin] = eval_rank1_state( ...
            xa, xb, xd, v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2);
        f1 = s1 - s1v;
        f2 = s2 - s2v;
        nrmF = sqrt(f1^2 + f2^2);
        if logical(nrmF < vpa('1e-135') * max(vpa(1), sqrt(s1^2 + s2^2)))
            break;
        end
        detJ = (1 + N11)*(1 + N22) - N12*N21;
        ds1 = -((1 + N22)*f1 - N12*f2) / detJ;
        ds2 = -(-N21*f1 + (1 + N11)*f2) / detJ;
        step = vpa(1);
        for ls = 1:15
            ns1 = s1 + step*ds1; ns2 = s2 + step*ds2;
            if logical(ns1 > 0 && ns2 > 0)
                nxa = vpa(1) + ns1*R1a + ns2*R2a;
                nxb = ns1*R1b + ns2*R2b;
                nxd = vpa(1) + ns1*R1d + ns2*R2d;
                [ns1v, ns2v] = eval_rank1_state( ...
                    nxa, nxb, nxd, v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2);
                nf = sqrt((ns1 - ns1v)^2 + (ns2 - ns2v)^2);
                if logical(nf < nrmF)
                    s1 = ns1; s2 = ns2;
                    break;
                end
            end
            step = step / 2;
        end
    end
    xa = vpa(1) + s1*R1a + s2*R2a;
    xb = s1*R1b + s2*R2b;
    xd = vpa(1) + s1*R1d + s2*R2d;
    [s1v, s2v, ~, ~, ~, ~, lmin] = eval_rank1_state( ...
        xa, xb, xd, v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2);
    Fa = xa - s1v*R1a - s2v*R2a - vpa(1);
    Fb = xb - s1v*R1b - s2v*R2b;
    Fd = xd - s1v*R1d - s2v*R2d - vpa(1);
    rel_res = sqrt(Fa^2 + 2*Fb^2 + Fd^2) / (sqrt(xa^2 + 2*xb^2 + xd^2) + sqrt(vpa(2)));
end

function [Fa, Fb, Fd, detDF, J, lmin] = eval_spd_state(xa, xb, xd, A1, A2, q1, q2)
    [l1, l2, c1, s1] = sym2_eig(xa, xb, xd);
    lmin = l2;
    p1_q1 = l1^(-q1); p2_q1 = l2^(-q1);
    p1_q2 = l1^(-q2); p2_q2 = l2^(-q2);
    % X^{-q} = U diag(l1^{-q}, l2^{-q}) U^T
    X1a = c1^2*p1_q1 + s1^2*p2_q1; X1b = c1*s1*(p1_q1 - p2_q1); X1d = s1^2*p1_q1 + c1^2*p2_q1;
    X2a = c1^2*p1_q2 + s1^2*p2_q2; X2b = c1*s1*(p1_q2 - p2_q2); X2d = s1^2*p1_q2 + c1^2*p2_q2;
    Xq1 = [X1a, X1b; X1b, X1d];
    Xq2 = [X2a, X2b; X2b, X2d];
    F = [xa, xb; xb, xd] - A1*Xq1*A1 - A2*Xq2*A2 - vpa(eye(2));
    Fa = F(1,1); Fb = F(1,2); Fd = F(2,2);

    if nargout > 3
        g11_1 = q1*p1_q1/l1; g22_1 = q1*p2_q1/l2;
        g11_2 = q2*p1_q2/l1; g22_2 = q2*p2_q2/l2;
        dl = l2 - l1;
        if logical(abs(dl) < vpa('1e-135'))
            g12_1 = g11_1; g12_2 = g11_2;
        else
            g12_1 = (p1_q1 - p2_q1)/dl; g12_2 = (p1_q2 - p2_q2)/dl;
        end
        G1 = [g11_1, g12_1; g12_1, g22_1];
        G2 = [g11_2, g12_2; g12_2, g22_2];
        U = [c1, -s1; s1, c1];
        sq2 = sqrt(vpa(2));
        basis = {[vpa(1), vpa(0); vpa(0), vpa(0)], ...
                 [vpa(0), vpa(0); vpa(0), vpa(1)], ...
                 [vpa(0), 1/sq2; 1/sq2, vpa(0)]};
        J = vpa(eye(3));
        for j = 1:3
            H = basis{j};
            Uh = U.' * H * U;
            Y1 = A1 * (U * (G1 .* Uh) * U.') * A1;
            Y2 = A2 * (U * (G2 .* Uh) * U.') * A2;
            Y = Y1 + Y2;
            J(1, j) = J(1, j) + Y(1,1);
            J(2, j) = J(2, j) + Y(2,2);
            J(3, j) = J(3, j) + sq2 * Y(1,2);
        end
        detDF = det(J);
    end
end

function [xa, xb, xd, resX, detDF, lmin] = refine_3d_spd_newton(xa0, xb0, xd0, A1, A2, q1, q2)
    xa = xa0; xb = xb0; xd = xd0;
    sq2 = sqrt(vpa(2));
    for k = 1:30
        [Fa, Fb, Fd, detDF, J, lmin] = eval_spd_state(xa, xb, xd, A1, A2, q1, q2);
        fv = [Fa; Fd; sq2*Fb];
        nrmF = sqrt(sum(fv.^2));
        resX = nrmF / (sqrt(xa^2 + 2*xb^2 + xd^2) + sq2);
        if logical(resX < vpa('1e-142'))
            break;
        end
        dv = -J \ fv;
        da = dv(1); dd = dv(2); db = dv(3) / sq2;
        step = vpa(1);
        for ls = 1:15
            na = xa + step*da; nb = xb + step*db; nd = xd + step*dd;
            if logical(na > 0 && na*nd - nb^2 > 0)
                [nFa, nFb, nFd] = eval_spd_state(na, nb, nd, A1, A2, q1, q2);
                nf = sqrt(nFa^2 + nFd^2 + 2*nFb^2);
                if logical(nf < nrmF)
                    xa = na; xb = nb; xd = nd;
                    break;
                end
            end
            step = step / 2;
        end
    end
    [Fa, Fb, Fd, detDF, ~, lmin] = eval_spd_state(xa, xb, xd, A1, A2, q1, q2);
    resX = sqrt(Fa^2 + 2*Fb^2 + Fd^2) / (sqrt(xa^2 + 2*xb^2 + xd^2) + sq2);
end

function [resD, detT, dets_A, trs_A, A1a, Acell] = build_exact_data(q1_s, q2_s, lam1_s, lam2_s, c_s, eps_s)
    q1 = vpa(q1_s); q2 = vpa(q2_s);
    lam1 = vpa(lam1_s); lam2 = vpa(lam2_s);
    c = vpa(c_s); em = vpa(eps_s);
    s = sqrt(1 - c*c);
    d1 = 1 - 1/lam1; d2 = 1 - 1/lam2;
    u1a = sqrt(d1)*c; u1b = sqrt(d2)*s;
    C1a = (1 - em)*u1a^2 + em*d1/2;
    C1b = (1 - em)*u1a*u1b;
    C1d = (1 - em)*u1b^2 + em*d2/2;
    C2a = d1 - C1a; C2b = -C1b; C2d = d2 - C1d;

    r = lam1 / lam2;
    t = log(r) / 2;
    w1 = sinh(q1*t) / sinh(t);
    w2 = sinh(q2*t) / sinh(t);

    qs = [q1, q2];
    Cas = [C1a, C2a]; Cbs = [C1b, C2b]; Cds = [C1d, C2d];
    half = vpa('0.5');
    Ba = vpa(zeros(2,2)); Bb = vpa(zeros(2,2)); % store per term
    Bcell = cell(1,2); Acell = cell(1,2);
    dets_A = vpa(zeros(1,2)); trs_A = vpa(zeros(1,2));
    for i = 1:2
        qi = qs(i);
        s1 = r^(-(qi - 1)/2);
        ma = s1*s1*Cas(i); mb = s1*Cbs(i); mc = Cds(i);
        detM = s1*s1*(Cas(i)*Cds(i) - Cbs(i)^2);
        if logical(em == 0)
            if logical(abs(detM) < vpa('1e-130') * max(vpa(1), s1*s1))
                detM = vpa(0);
            end
            assert(logical(detM >= 0), 'detM negative in rank-1 case');
        else
            assert(logical(detM > 0), 'detM not strictly positive');
        end
        sqDet = sqrt(detM);
        denom = sqrt(ma + mc + 2*sqDet);
        sa = (ma + sqDet) / denom; sb = mb / denom; sc = (mc + sqDet) / denom;
        b11 = sa / s1; b12 = sb; b21 = sb / s1; b22 = sc;
        Bcell{i} = [b11, b12; b21, b22];

        a11 = lam1^((qi+1)/2)*b11;
        a12 = lam1^(qi/2)*lam2^(half)*b12;
        a21 = lam2^(qi/2)*lam1^(half)*b21;
        a22 = lam2^((qi+1)/2)*b22;
        off = (a12 + a21) / 2;
        Acell{i} = [a11, off; off, a22];
        dets_A(i) = a11*a22 - off^2;
        trs_A(i)  = a11 + a22;
    end
    A1a = Acell{1}(1,1);
    % Check A2(1,1) > 0 too
    assert(logical(Acell{2}(1,1) > 0), 'A2(1,1) not positive');

    Ws = {[q1, w1; w1, q1], [q2, w2; w2, q2]};
    sq2 = sqrt(vpa(2));
    basis = {[vpa(1), vpa(0); vpa(0), vpa(0)], ...
             [vpa(0), vpa(0); vpa(0), vpa(1)], ...
             [vpa(0), 1/sq2; 1/sq2, vpa(0)]};
    T = vpa(eye(3));
    for j = 1:3
        H = basis{j};
        Y = vpa(zeros(2));
        for i = 1:2
            Bi = Bcell{i};
            Y = Y + Bi.' * (Ws{i} .* H) * Bi;
        end
        T(1, j) = T(1, j) + Y(1,1);
        T(2, j) = T(2, j) + Y(2,2);
        T(3, j) = T(3, j) + sq2 * Y(1,2);
    end

    D = [lam1, vpa(0); vpa(0), lam2];
    Dq1 = [lam1^(-q1), vpa(0); vpa(0), lam2^(-q1)];
    Dq2 = [lam1^(-q2), vpa(0); vpa(0), lam2^(-q2)];
    F = D - Acell{1}*Dq1*Acell{1} - Acell{2}*Dq2*Acell{2} - vpa(eye(2));
    resD = sqrt(sum(sum(F.^2))) / (sqrt(lam1^2 + lam2^2) + sqrt(vpa(2)));
    detT = det(T);
end

function sols_rank1 = verify_rank1_three_solutions()
    q1 = vpa('0.5'); q2 = vpa('12');
    lam1 = vpa('1e8'); lam2 = vpa('20');
    c = vpa('0.08');
    s = sqrt(1 - c*c);
    d1 = 1 - 1/lam1; d2 = 1 - 1/lam2;

    v1a = sqrt(lam1)*sqrt(d1)*c;  v1b = sqrt(lam2)*sqrt(d2)*s;
    v2a = -sqrt(lam1)*sqrt(d1)*s; v2b = sqrt(lam2)*sqrt(d2)*c;
    R1a = v1a^2; R1b = v1a*v1b; R1d = v1b^2;
    R2a = v2a^2; R2b = v2a*v2b; R2d = v2b^2;
    b1sq = 1 / (lam1^(-q1)*v1a^2 + lam2^(-q1)*v1b^2);
    b2sq = 1 / (lam1^(-q2)*v2a^2 + lam2^(-q2)*v2b^2);

    % Check exact Jacobian det at D
    [resD, detT] = build_exact_data('0.5', '12', '1e8', '20', '0.08', '0');
    fprintf('Rank-1 D = diag(1e8, 20): det_{S_2} DF^(0)(D) = %s, resD = %s\n', ...
        char(vpa(detT, 12)), char(vpa(resD, 5)));
    assert(logical(detT < vpa('-1.18') && detT > vpa('-1.19')), 'Unexpected detT');
    assert(logical(resD < vpa('1e-140')), 'resD too large');

    % Four strict alternating signs at t in {0, 0.99, 1.01, 200}
    t_labels = {'0', '0.99', '1.01', '200'};
    g_vals = vpa(zeros(1, 4));
    for k = 1:4
        tv = vpa(t_labels{k});
        [~, xa, xb, xd] = solve_psi_newton(tv, R1a, R1b, R1d, R2a, R2b, R2d, ...
            v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2, vpa('1e-60'));
        [~, s2v] = eval_rank1_state(xa, xb, xd, v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2);
        g_vals(k) = tv - s2v;
        fprintf('  g_0(%s) = %s\n', t_labels{k}, char(vpa(g_vals(k), 10)));
    end
    assert(logical(g_vals(1) < 0 && g_vals(2) > 0 && g_vals(3) < 0 && g_vals(4) > 0), ...
        'Sign alternation failed');

    % Refine the three distinct SPD solutions to machine precision at 150 digits
    [u_lo] = solve_psi_newton(vpa('0.0563'), R1a, R1b, R1d, R2a, R2b, R2d, ...
        v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2, vpa('1e-30'));
    [u_hi] = solve_psi_newton(vpa('68'), R1a, R1b, R1d, R2a, R2b, R2d, ...
        v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2, vpa('1e-30'));

    starts = [u_lo, vpa('0.0563'); vpa('1'), vpa('1'); u_hi, vpa('68')];
    names = {'X_lo', 'X_mid (=D)', 'X_hi'};
    t_out = vpa(zeros(1, 3));
    sols_rank1 = cell(1, 3);
    fprintf('Three distinct SPD solutions (unified res(X) = ||F(X)||_F/(||X||_F+||I_2||_F)):\n');
    for k = 1:3
        [~, s2, xa, xb, xd, rel_res, lmin] = refine_2d_newton( ...
            starts(k,1), starts(k,2), R1a, R1b, R1d, R2a, R2b, R2d, ...
            v1a, v1b, v2a, v2b, b1sq, b2sq, q1, q2);
        t_out(k) = s2;
        sols_rank1{k} = [xa, xb, xd];
        fprintf('  %-10s: t=%s, lmin=%s, X=[[%s, %s], [%s, %s]], res=%s\n', ...
            names{k}, char(vpa(s2, 10)), char(vpa(lmin, 8)), ...
            char(vpa(xa, 9)), char(vpa(xb, 8)), char(vpa(xb, 8)), char(vpa(xd, 8)), ...
            char(vpa(rel_res, 5)));
        assert(logical(lmin > 1), 'Solution not > I_2');
        assert(logical(rel_res < vpa('1e-130')), 'Residual too large');
    end
    assert(logical(t_out(1) > 0 && t_out(1) < vpa('0.99') && ...
                   abs(t_out(2) - 1) < vpa('1e-130') && ...
                   t_out(3) > vpa('1.01') && t_out(3) < 200), 'Roots outside brackets');
end

function verify_strict_spd_perturbations(sols_rank1)
    cfgs = {
        '0.5', '12', '1e8',  '20', '0.08', '1e-100', '-1.186146';
        '0.5', '10', '1e12', '50', '0.05', '1e-120', '-0.842369';
    };
    for k = 1:size(cfgs, 1)
        [resD, detT, dets_A, trs_A, A1a, Acell] = build_exact_data( ...
            cfgs{k,1}, cfgs{k,2}, cfgs{k,3}, cfgs{k,4}, cfgs{k,5}, cfgs{k,6});
        fprintf('  (q1,q2)=(%s,%s), lam=(%s,%s), c=%s, eps=%s:\n', ...
            cfgs{k,1}, cfgs{k,2}, cfgs{k,3}, cfgs{k,4}, cfgs{k,5}, cfgs{k,6});
        fprintf('    det(A1)=%s, tr(A1)=%s\n', char(vpa(dets_A(1), 6)), char(vpa(trs_A(1), 6)));
        fprintf('    det(A2)=%s, tr(A2)=%s\n', char(vpa(dets_A(2), 6)), char(vpa(trs_A(2), 6)));
        fprintf('    res(D)=%s, det_{S_2} DF(D)=%s\n', ...
            char(vpa(resD, 5)), char(vpa(detT, 10)));
        assert(logical(A1a > 0 && dets_A(1) > 0 && trs_A(1) > 0), 'A1 not SPD');
        assert(logical(dets_A(2) > 0 && trs_A(2) > 0), 'A2 not SPD');
        assert(logical(resD < vpa('1e-140')), 'Residual too large');
        assert(logical(abs(detT - vpa(cfgs{k,7})) < vpa('1e-5')), 'detT mismatch');
        assert(logical(detT < 0), 'detT not negative');

        % Explicitly certify ALL THREE distinct SPD solutions for (0.5, 12)
        if k == 1
            fprintf('    Three distinct SPD solutions of the strictly SPD equation:\n');
            q1 = vpa(cfgs{k,1}); q2 = vpa(cfgs{k,2});
            names = {'X_lo', 'X_mid (=D)', 'X_hi'};
            dets_sol = vpa(zeros(1, 3));
            x11_sol = vpa(zeros(1, 3));
            for j = 1:3
                s0 = sols_rank1{j};
                [xa, xb, xd, resX, detX, lmin] = refine_3d_spd_newton( ...
                    s0(1), s0(2), s0(3), Acell{1}, Acell{2}, q1, q2);
                dets_sol(j) = detX;
                x11_sol(j) = xa;
                fprintf('      %-10s: lmin=%s, X=[[%s, %s], [%s, %s]], detDF=%s, res=%s\n', ...
                    names{j}, char(vpa(lmin, 8)), ...
                    char(vpa(xa, 9)), char(vpa(xb, 8)), char(vpa(xb, 8)), char(vpa(xd, 8)), ...
                    char(vpa(detX, 8)), char(vpa(resX, 5)));
                assert(logical(lmin > 1), 'Strictly SPD solution not > I_2');
                assert(logical(resX < vpa('1e-140')), 'Strictly SPD solution residual too large');
            end
            assert(logical(dets_sol(1) > 0 && dets_sol(2) < 0 && dets_sol(3) > 0), ...
                'Unexpected Jacobian determinant signs for strictly SPD 3 solutions');
            assert(logical(x11_sol(1) < x11_sol(2) && x11_sol(2) < x11_sol(3)), ...
                'Solutions not strictly separated');
        end
    end
end
