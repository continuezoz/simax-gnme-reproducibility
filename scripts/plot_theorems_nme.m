%% plot_theorems_nme.m
% Generates four standalone, classic MATLAB/SIAM-style panels (vector PDF +
% 300-dpi PNG preview) with zero baked-in panel titles or (a)/(b) labels,
% box on, inward ticks, and zero canvas annotations/leader lines:
%   figures/fig1a_threshold.{pdf,png} (or figures/{pdf,png}/ if present)
%   figures/fig1b_kernel.{pdf,png}
%   figures/fig2a_regions.{pdf,png}
%   figures/fig2b_determinant.{pdf,png}
%
% Subfigure labels (a), (b) are placed centered below each panel in LaTeX
% via \usepackage[caption=false]{subfig}.
%
% Run from the repository root (or simax/):
%   matlab -batch "run('scripts/plot_theorems_nme.m')"

script_dir = fileparts(mfilename('fullpath'));
simax_dir  = fileparts(script_dir);
fig_dir    = fullfile(simax_dir, 'figures');
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end

% Restrained publication palette
NAVY = [23,  62, 105] / 255;   % #173e69
RED  = [184, 64,  37] / 255;   % #b84025
TEAL = [0,  119, 108] / 255;   % #00776c
GOLD = [213, 132, 24] / 255;   % #d58418
GRAY = [82,  91,  99] / 255;   % #525b63
LGRY = [190, 190, 190] / 255;

font_name = 'Times New Roman';

% Self-contained inline data:
% (1) Minimum spectral norms ||A||_2 among 21 randomly sampled Q = I_n
%     instances (n in {2,3,4}) with three numerically verified distinct HPD
%     solutions at each exponent q in {1.25, 1.5, 2, 3, 4}.
q_hits = [1.25, 1.5, 2.0, 3.0, 4.0];
a_hits = [6.9291763353166465, 3.2237959825020526, 2.000202556960021, ...
          1.2990783117638887, 1.0406070378828465];

% (2) The 12 exponent pairs (q1, q2) listed in Table 1.
pq1 = [0.5, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0, 1.5, 1.5, 2.0, 2.0];
pq2 = [1.25, 1.5, 2.0, 3.0, 1.25, 1.5, 2.0, 3.0, 2.0, 3.0, 2.5, 3.0];

%% 1a. Single-term uniqueness threshold c_*(q) vs q^{-1/2}
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', ...
    'Position', [1, 1, 3.9, 3.15]);
ax = axes(fig);
hold(ax, 'on');

q_vec = linspace(1.1, 4.25, 500);
c_vec = sqrt(q_vec.^q_vec ./ (q_vec - 1).^(q_vec + 1));

fill(ax, [q_vec, fliplr(q_vec)], [0.35 * ones(size(q_vec)), fliplr(c_vec)], ...
    [232, 242, 248]/255, 'EdgeColor', 'none', 'HandleVisibility', 'off');
h1 = plot(ax, q_vec, c_vec, '-', 'Color', NAVY, 'LineWidth', 1.75, ...
    'DisplayName', '$c_*(q)$');
h2 = plot(ax, q_vec, q_vec.^(-0.5), '--', 'Color', GRAY, 'LineWidth', 1.3, ...
    'DisplayName', '$q^{-1/2}$');
h3 = scatter(ax, q_hits, a_hits, 34, 'filled', 'MarkerFaceColor', RED, ...
    'MarkerEdgeColor', 'w', 'LineWidth', 1.0, 'DisplayName', '3-sol.\ samples ($Q=I$)');

set(ax, 'YScale', 'log', 'XLim', [1.1, 4.25], 'YLim', [0.4, 15], ...
    'XTick', [1.25, 2, 3, 4], 'XTickLabel', {'$1.25$', '$2$', '$3$', '$4$'}, ...
    'YTick', [0.5, 1, 2, 4, 8], 'YTickLabel', {'$0.5$', '$1$', '$2$', '$4$', '$8$'}, ...
    'TickLabelInterpreter', 'latex', ...
    'Box', 'on', 'TickDir', 'in', 'LineWidth', 1.0, ...
    'XColor', 'k', 'YColor', 'k', 'FontName', font_name, 'FontSize', 12, ...
    'XGrid', 'on', 'YGrid', 'on', 'GridLineStyle', ':', 'GridAlpha', 0.16, ...
    'GridColor', [0, 0, 0], 'YMinorGrid', 'off', 'YMinorTick', 'on', 'Layer', 'top');
xlabel(ax, '$q$', 'Interpreter', 'latex', 'FontSize', 13, 'Color', 'k');
ylabel(ax, '$\|A\|_2 / \mu^{(q+1)/2}$', 'Interpreter', 'latex', 'FontSize', 13, 'Color', 'k');
lg = legend(ax, [h1, h2, h3], 'Location', 'northeast', 'Interpreter', 'latex', ...
    'FontSize', 11.2, 'Box', 'on', 'Color', 'w', 'EdgeColor', LGRY);
lg.ItemTokenSize = [18, 10];
hold(ax, 'off');

save_panel(fig, fig_dir, 'fig1a_threshold');

%% 1b. Weighted kernel K_2(x, y) with vertical colorbar (no text/arrows inside)
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', ...
    'Position', [1, 1, 4.15, 3.15]);
ax = axes(fig);
hold(ax, 'on');

xy = linspace(1, 4, 301);
[X, Y] = meshgrid(xy, xy);
wf = @(v) (4 + 12 * (v - 1)) ./ (1 + 12 ./ (v.^2));
K = ((X + Y) ./ (X .* Y).^2) .* sqrt(wf(X) .* wf(Y));
[kmax, max_lin] = max(K(:));
[r_max, c_max] = ind2sub(size(K), max_lin);
assert(abs(kmax - 1.0) < 1e-12 && r_max == 101 && c_max == 101, ...
    sprintf('Kernel max check failed: max=%.15f at (%d,%d)', kmax, r_max, c_max));

levels = [0.6, 0.8, 0.9, 0.95, 0.99, 1.0];
K_idx = interp1(levels, 0:5, K, 'linear', 'extrap');
K_idx = max(0, min(5, K_idx));
band_cmap = [
    209, 230, 238;   % [0.6, 0.8)
    153, 205, 214;   % [0.8, 0.9)
    107, 182, 191;   % [0.9, 0.95)
     58, 142, 155;   % [0.95, 0.99)
     24,  85, 117;   % [0.99, 1.0]
] / 255;

contourf(ax, X, Y, K_idx, 0:5, 'LineStyle', 'none');
colormap(ax, band_cmap);
clim(ax, [0, 5]);
contour(ax, X, Y, K, [0.8, 0.9, 0.95, 0.99], ...
    'LineColor', [21, 59, 80]/255, 'LineWidth', 1.0);

scatter(ax, 2, 2, 46, 'filled', 'MarkerFaceColor', RED, ...
    'MarkerEdgeColor', 'w', 'LineWidth', 1.0);

axis(ax, 'square');
set(ax, 'XLim', [1, 4], 'YLim', [1, 4], 'XTick', [1, 2, 3, 4], 'YTick', [1, 2, 3, 4], ...
    'TickLabelInterpreter', 'latex', ...
    'Box', 'on', 'TickDir', 'in', 'LineWidth', 1.0, ...
    'XColor', 'k', 'YColor', 'k', 'FontName', font_name, 'FontSize', 12, ...
    'Layer', 'top');
xlabel(ax, '$x$', 'Interpreter', 'latex', 'FontSize', 13, 'Color', 'k');
ylabel(ax, '$y$', 'Interpreter', 'latex', 'FontSize', 13, 'Color', 'k');

cb = colorbar(ax, 'eastoutside');
cb.Ticks = 0:5;
cb.TickLabels = {'$0.6$', '$0.8$', '$0.9$', '$0.95$', '$0.99$', '$1.0$'};
cb.TickLabelInterpreter = 'latex';
cb.FontName = font_name;
cb.FontSize = 11.5;
cb.LineWidth = 1.0;
cb.TickDirection = 'in';
cb.Color = 'k';
hold(ax, 'off');

save_panel(fig, fig_dir, 'fig1b_kernel');

%% 2a. Two-term exponent regions (legend only, zero canvas text)
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', ...
    'Position', [1, 1, 3.9, 3.15]);
ax = axes(fig);
hold(ax, 'on');
set(ax, 'Color', [252, 241, 235]/255);

% Dummy patch for background legend entry
h_mult = fill(ax, [0, 0, 0], [0, 0, 0], [252, 241, 235]/255, ...
    'EdgeColor', [0.78, 0.68, 0.63], 'LineWidth', 1.0, 'DisplayName', 'Multiplicity');

% Unit square (max_k q_k <= 1)
h_sq = fill(ax, [0, 1, 1, 0], [0, 0, 1, 1], [216, 239, 233]/255, ...
    'EdgeColor', TEAL, 'LineWidth', 1.0, 'DisplayName', '$\max_k q_k \le 1$');

% Subtle dotted grid drawn over fills but beneath curves/markers
for g = 1:3
    plot(ax, [g, g], [0, 3.25], ':', 'Color', [0, 0, 0, 0.16], 'LineWidth', 1.0, ...
        'HandleVisibility', 'off');
    plot(ax, [0, 3.25], [g, g], ':', 'Color', [0, 0, 0, 0.16], 'LineWidth', 1.0, ...
        'HandleVisibility', 'off');
end

h_diag = plot(ax, [0, 3.25], [0, 3.25], '-', 'Color', NAVY, 'LineWidth', 1.9, ...
    'DisplayName', '$q_1 = q_2$');
h_pts = scatter(ax, pq1, pq2, 34, 'filled', 'MarkerFaceColor', RED, ...
    'MarkerEdgeColor', 'w', 'LineWidth', 1.0, 'DisplayName', 'Table 1 pairs');

set(ax, 'XLim', [0, 3.25], 'YLim', [0, 3.25], ...
    'XTick', [0, 1, 2, 3], 'YTick', [0, 1, 2, 3], ...
    'TickLabelInterpreter', 'latex', ...
    'Box', 'on', 'TickDir', 'in', 'LineWidth', 1.0, ...
    'XColor', 'k', 'YColor', 'k', 'FontName', font_name, 'FontSize', 12.5, ...
    'Layer', 'top');
xlabel(ax, '$q_1$', 'Interpreter', 'latex', 'FontSize', 13.5, 'Color', 'k');
ylabel(ax, '$q_2$', 'Interpreter', 'latex', 'FontSize', 13.5, 'Color', 'k');
lg = legend(ax, [h_sq, h_diag, h_mult, h_pts], 'Location', 'southeast', ...
    'Interpreter', 'latex', 'FontSize', 11.8, 'Box', 'on', 'Color', 'w', ...
    'EdgeColor', LGRY);
lg.ItemTokenSize = [18, 10];
hold(ax, 'off');

save_panel(fig, fig_dir, 'fig2a_regions');

%% 2b. Rank-one construction determinant J(lambda)
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', ...
    'Position', [1, 1, 3.9, 3.15]);
ax = axes(fig);
hold(ax, 'on');

symlog = @(y) (abs(y) <= 1) .* y + (abs(y) > 1) .* sign(y) .* (1 + log10(max(abs(y), 1)));
lam = logspace(1, 12, 500);
plot(ax, [10, 1e12], [0, 0], '-', 'Color', [53, 59, 68]/255, 'LineWidth', 1.0, ...
    'HandleVisibility', 'off');

cfgs = {
    0.5, 2, NAVY, '-',  '$(0.5,2)$';
    1,   2, TEAL, '--', '$(1,2)$';
    1,   3, RED,  '-',  '$(1,3)$';
    2,   3, GOLD, '-.', '$(2,3)$';
};
hs = gobjects(4, 1);
for ic = 1:4
    q1 = cfgs{ic, 1}; q2 = cfgs{ic, 2};
    detv = det_rank_one_vec(q1, q2, lam);
    hs(ic) = plot(ax, lam, symlog(detv), cfgs{ic, 4}, 'Color', cfgs{ic, 3}, ...
        'LineWidth', 1.55, 'DisplayName', cfgs{ic, 5});
    last2 = det_rank_one_vec(q1, q2, [1e10, 1e12]);
    fprintf('Pair (%.1f, %.1f): log slope = %.4f\n', q1, q2, log10(last2(2)/last2(1))/2);
end

yt_raw = [-1e10, -1e7, -1e4, -10, 0, 1];
yt_pos = symlog(yt_raw);
yt_lbl = {'$-10^{10}$', '$-10^{7}$', '$-10^{4}$', '$-10^{1}$', '$0$', '$10^{0}$'};

set(ax, 'XScale', 'log', 'XLim', [10, 1e12], 'YLim', [symlog(-1e11), symlog(9)], ...
    'XTick', [10, 1e4, 1e8, 1e12], ...
    'XTickLabel', {'$10^{1}$', '$10^{4}$', '$10^{8}$', '$10^{12}$'}, ...
    'YTick', yt_pos, 'YTickLabel', yt_lbl, ...
    'TickLabelInterpreter', 'latex', ...
    'Box', 'on', 'TickDir', 'in', 'LineWidth', 1.0, ...
    'XColor', 'k', 'YColor', 'k', 'FontName', font_name, 'FontSize', 12.5, ...
    'XGrid', 'on', 'YGrid', 'on', 'GridLineStyle', ':', 'GridAlpha', 0.16, ...
    'GridColor', [0, 0, 0], 'XMinorGrid', 'off', 'XMinorTick', 'off', ...
    'YMinorTick', 'off', 'Layer', 'top');
xlabel(ax, '$\lambda$', 'Interpreter', 'latex', 'FontSize', 13.5, 'Color', 'k');
ylabel(ax, '$J(\lambda)$', 'Interpreter', 'latex', 'FontSize', 13.5, 'Color', 'k');
lg = legend(ax, hs, 'Location', 'southwest', 'NumColumns', 2, ...
    'Interpreter', 'latex', 'FontSize', 11.8, 'Box', 'on', ...
    'Color', 'w', 'EdgeColor', LGRY);
lg.ItemTokenSize = [18, 10];
hold(ax, 'off');

save_panel(fig, fig_dir, 'fig2b_determinant');

%% Local helpers
function save_panel(fig, fig_dir, stem)
    pdf_dir = fullfile(fig_dir, 'pdf');
    png_dir = fullfile(fig_dir, 'png');
    if isfolder(pdf_dir) && isfolder(png_dir)
        out_pdf = fullfile(pdf_dir, [stem, '.pdf']);
        out_png = fullfile(png_dir, [stem, '.png']);
    else
        out_pdf = fullfile(fig_dir, [stem, '.pdf']);
        out_png = fullfile(fig_dir, [stem, '.png']);
    end
    exportgraphics(fig, out_pdf, 'ContentType', 'vector');
    exportgraphics(fig, out_png, 'Resolution', 300);
    close(fig);
    fprintf('Saved %s\nSaved %s\n', out_pdf, out_png);
end

function det_val = det_rank_one_vec(q1, q2, lam)
    qv = [q1; q2];
    ev = max(1, qv);
    d = lam.^((ev - qv) / 2);
    r = lam.^((ev - 1) / 2);
    t = 0.5 * log(lam);
    w = zeros(2, numel(lam));
    for i = 1:2
        w(i, :) = exp((qv(i) - 1) * t) .* (1 - exp(-2 * qv(i) * t)) ./ (1 - exp(-2 * t));
    end
    n_ij = @(i, j) 0.25 * (qv(i) * ((d(i, :) .* r(j, :)).^2 + 1) + 2 * w(i, :) .* d(i, :) .* r(j, :)) ...
        ./ ((1 + d(i, :).^2) .* (1 + r(i, :).^2));
    det_val = (1 + n_ij(1, 1)) .* (1 + n_ij(2, 2)) - n_ij(1, 2) .* n_ij(2, 1);
end
