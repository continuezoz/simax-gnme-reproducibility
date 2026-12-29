function reproduce()
%REPRODUCE Master reproduction script for:
%   "Sharp Uniqueness Thresholds and an Exponent Dichotomy for the Matrix
%    Equation X - sum_{k=1}^m A_k^* X^{-q_k} A_k = Q"
%   by Yan Xu and Ze Zhang.
%
% Requirements:
%   - MATLAB R2026b (or compatible recent release)
%   - Symbolic Math Toolbox
%
% Usage (from the repository root):
%   matlab -batch "run('reproduce.m')"

repo_root = fileparts(mfilename('fullpath'));
addpath(fullfile(repo_root, 'scripts'));

scripts = {
    'scripts/verify_interior_contraction.m', 'Corollaries 3.6-3.7 & Table SM6';
    'scripts/verify_twoterm_examples.m',     'Fig. 1(a), Table 1, 90-dps slopes & 2x2 relaxation';
    'scripts/verify_QeqI_multiplicity.m',    'Theorem 5.6 asymptotics & Table SM2';
    'scripts/benchmark_common_exp_solvers.m','Table 2 solver benchmark (n=50,200,500)';
    'scripts/verify_rational_certificate.m', 'SM1 exact rational certificate (Table SM1)';
    'scripts/verify_QeqI_highprec.m',        'SM2 150-digit Q=I_2 verification (Tables SM3-SM5)';
    'scripts/plot_theorems_nme.m',           'Figures 1(a)-(b) and 2(a)-(b)';
};

t_total = tic;
fprintf('=================================================================\n');
fprintf('  SIMAX Reproducibility Suite (7 MATLAB scripts)\n');
fprintf('  Repository root: %s\n', repo_root);
fprintf('=================================================================\n\n');

for idx = 1:size(scripts, 1)
    script_rel = scripts{idx, 1};
    label = scripts{idx, 2};
    script_abs = fullfile(repo_root, script_rel);
    assert(isfile(script_abs), sprintf('Missing script: %s', script_abs));
    fprintf('>>> [%d/%d] Running %s (%s)\n', idx, size(scripts, 1), script_rel, label);
    t_one = tic;
    run_isolated(script_abs);
    fprintf('<<< [%d/%d] Completed %s in %.2f s\n\n', idx, size(scripts, 1), script_rel, toc(t_one));
end

fprintf('=================================================================\n');
fprintf('  ALL %d REPRODUCTION SCRIPTS PASSED (total %.2f s)\n', size(scripts, 1), toc(t_total));
fprintf('=================================================================\n');
end

function run_isolated(script_abs)
% Run each script in its own function workspace so loop indices and
% onCleanup handles (e.g., Symbolic Math Toolbox digits()) never leak.
    run(script_abs);
end