%% plot_okr_vs_scotoma_and_cone_loss.m
% Produces three separate figures:
%
% Figure 1: Simulated OKR gain vs. % scotoma coverage (both superior + inferior)
%   - Black lines, gray CI bands, 0% scotoma = 1, 100% scotoma = 0
%
% Figure 2: Simulated OKR gain vs. % scotoma coverage (superior only)
%   - Black line, gray CI band, 0% scotoma = 1, 100% scotoma = 0
%
% Figure 3: Empirical OKR gain vs. % cone loss
%   - WT in black, cone-DTR groups in red (superior/270) and blue (inferior/90)
%   - WT normalized to 1 for both conventions
%
% Requires: load_data.m, stats_helpers.m (same folder)

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

data = load_data();
S    = stats_helpers();

N_BOOT = 10000;
rng(42);

%% ── Color definitions ────────────────────────────────────────────────────
wt_color   = [0,   0,   0  ];           % black for WT
cDTR_color = [23,  121, 119] / 256;     % teal (unused directly but available)
Sup_color  = [175, 68,  69 ] / 256;     % red for superior / 270 deg
Inf_color  = [0,   81,  136] / 256;     % blue for inferior / 90 deg

scotoma_bins = data.scotoma_bins;   % [0 5 15 25 35 45 55 65 75 85 95 100]
x_fill = [scotoma_bins, fliplr(scotoma_bins)];

%% ── Simulated OKR: mean +- bootstrap CI, normalized 0%->1, 100%->0 ──────
% Superior (270 deg)
y1_raw     = mean(data.scotoma_OKR_superior, 1);
y1_sem_raw = std(data.scotoma_OKR_superior, 0, 1) / sqrt(size(data.scotoma_OKR_superior, 1));
[y1_mean, y1_sem] = S.normalize_to_endpoints(y1_raw, y1_sem_raw);

% Inferior (90 deg)
y2_raw     = mean(data.scotoma_OKR_inferior, 1);
y2_sem_raw = std(data.scotoma_OKR_inferior, 0, 1) / sqrt(size(data.scotoma_OKR_inferior, 1));
[y2_mean, y2_sem] = S.normalize_to_endpoints(y2_raw, y2_sem_raw);

% Bootstrap CI bands for simulated OKR
boot_sup = S.bootstrap_mean_by_bin(data.scotoma_OKR_superior, N_BOOT);
boot_inf = S.bootstrap_mean_by_bin(data.scotoma_OKR_inferior, N_BOOT);

% Normalize each bootstrap iteration the same way
v0_sup = y1_raw(1); v100_sup = y1_raw(end); rng_sup = v0_sup - v100_sup;
v0_inf = y2_raw(1); v100_inf = y2_raw(end); rng_inf = v0_inf - v100_inf;
boot_sup_norm = (boot_sup - v100_sup) / rng_sup;   % [12 x N_BOOT]
boot_inf_norm = (boot_inf - v100_inf) / rng_inf;

ci_sup_lo = prctile(boot_sup_norm,  2.5, 2)';   % [1 x 12]
ci_sup_hi = prctile(boot_sup_norm, 97.5, 2)';
ci_inf_lo = prctile(boot_inf_norm,  2.5, 2)';
ci_inf_hi = prctile(boot_inf_norm, 97.5, 2)';

%% ── Empirical groups: OKR mean +- SEM, normalized to WT = 1 ─────────────
emp_groups = struct( ...
    'name',    {'WT',              'DTR_30',              'DTR_31_50',              'DTR_50'}, ...
    'OKR_sup', {data.WT_OKR_superior, data.DTR_OKR_30_superior, data.DTR_OKR_31_50_superior, data.DTR_OKR_50_superior}, ...
    'OKR_inf', {data.WT_OKR_inferior, data.DTR_OKR_30_inferior, data.DTR_OKR_31_50_inferior, data.DTR_OKR_50_inferior} ...
);
n_groups = numel(emp_groups);

wt_sup_mean = mean(data.WT_OKR_superior);
wt_inf_mean = mean(data.WT_OKR_inferior);

% Measured cone loss x-axis (mean +- SEM per group, WT = 0)
cone_mean = [0,  23.0359,  38.8566,  62.2219];
cone_sem  = [0,   3.8945,   1.7028,   2.0396];

emp_y_sup     = zeros(1, n_groups);
emp_y_sup_sem = zeros(1, n_groups);
emp_y_inf     = zeros(1, n_groups);
emp_y_inf_sem = zeros(1, n_groups);

for g = 1:n_groups
    sup_vals = emp_groups(g).OKR_sup;
    inf_vals = emp_groups(g).OKR_inf;
    emp_y_sup(g)     = mean(sup_vals) / wt_sup_mean;
    emp_y_sup_sem(g) = (std(sup_vals) / sqrt(numel(sup_vals))) / wt_sup_mean;
    emp_y_inf(g)     = mean(inf_vals) / wt_inf_mean;
    emp_y_inf_sem(g) = (std(inf_vals) / sqrt(numel(inf_vals))) / wt_inf_mean;
end

marker_shapes = {'o','s','^','d'};   % WT, DTR_30, DTR_31_50, DTR_50
grp_labels    = {'WT', 'DTR 30', 'DTR 31-50', 'DTR 50+'};

save_dir = fullfile(pwd, 'figures');
if ~isfolder(save_dir); mkdir(save_dir); end

%% ── Figure 1: Simulated OKR gain vs. % scotoma (both superior + inferior) ─
fig1 = figure('Name','Simulated OKR vs scotoma (both)','NumberTitle','off', ...
       'Color','w','Position',[80 80 620 500]);
set(fig1,'defaultAxesFontName','Arial','defaultTextFontName','Arial', ...
         'defaultLegendFontName','Arial');
ax1 = axes(fig1);
hold on;

fill(x_fill, [ci_sup_lo, fliplr(ci_sup_hi)], ...
     [0.70 0.70 0.70], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
fill(x_fill, [ci_inf_lo, fliplr(ci_inf_hi)], ...
     [0.85 0.85 0.85], 'FaceAlpha', 0.5, 'EdgeColor', 'none');

h_sup = plot(scotoma_bins, y1_mean, '-',  'Color', [0 0 0], 'LineWidth', 2, ...
             'DisplayName', 'Superior (270\circ)');
h_inf = plot(scotoma_bins, y2_mean, '--', 'Color', [0 0 0], 'LineWidth', 2, ...
             'DisplayName', 'Inferior (90\circ)');

yline(1, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8, 'HandleVisibility', 'off');
yline(0, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8, 'HandleVisibility', 'off');

hold off;
xlabel('Scotoma coverage (%)', 'FontSize', 12);
ylabel('Normalized OKR gain  (0% = 1,  100% = 0)', 'FontSize', 12);
title({'Simulated OKR gain vs. scotoma coverage', 'mean \pm 95% bootstrap CI'}, ...
      'FontWeight', 'normal', 'FontSize', 12);
legend([h_sup, h_inf], {'Superior (270\circ)', 'Inferior (90\circ)'}, ...
       'Location', 'northeast', 'Box', 'off', 'FontSize', 10);
xlim([0 100]);
set(ax1, 'Box', 'off', 'TickDir', 'out', 'FontSize', 12, 'XTick', 0:20:100);
grid on;

exportgraphics(fig1, fullfile(save_dir,'simulated_okr_vs_scotoma.png'), 'Resolution', 150);
fprintf('Figure 1 saved: simulated_okr_vs_scotoma.png\n');

%% ── Figure 2: Simulated OKR gain vs. % scotoma (superior only) ──────────
fig2 = figure('Name','Simulated OKR vs scotoma (superior only)','NumberTitle','off', ...
       'Color','w','Position',[720 80 620 500]);
set(fig2,'defaultAxesFontName','Arial','defaultTextFontName','Arial', ...
         'defaultLegendFontName','Arial');
ax2 = axes(fig2);
hold on;

fill(x_fill, [ci_sup_lo, fliplr(ci_sup_hi)], ...
     [0.70 0.70 0.70], 'FaceAlpha', 0.5, 'EdgeColor', 'none');

plot(scotoma_bins, y1_mean, '-', 'Color', [0 0 0], 'LineWidth', 2);

yline(1, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8, 'HandleVisibility', 'off');
yline(0, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8, 'HandleVisibility', 'off');

hold off;
xlabel('Scotoma coverage (%)', 'FontSize', 12);
ylabel('Normalized OKR gain  (0% = 1,  100% = 0)', 'FontSize', 12);
title({'Simulated OKR gain vs. scotoma coverage', 'Superior (270\circ)  |  mean \pm 95% bootstrap CI'}, ...
      'FontWeight', 'normal', 'FontSize', 12);
xlim([0 100]);
set(ax2, 'Box', 'off', 'TickDir', 'out', 'FontSize', 12, 'XTick', 0:20:100);
grid on;

exportgraphics(fig2, fullfile(save_dir,'simulated_okr_vs_scotoma_superior.png'), 'Resolution', 150);
fprintf('Figure 2 saved: simulated_okr_vs_scotoma_superior.png\n');

%% ── Figure 3: Empirical OKR gain vs. % cone loss ─────────────────────────
% WT: black markers for both conditions
% DTR groups: Sup_color (red) for 270 deg, Inf_color (blue) for 90 deg

fig3 = figure('Name','Empirical OKR vs cone loss','NumberTitle','off', ...
       'Color','w','Position',[80 580 620 500]);
set(fig3,'defaultAxesFontName','Arial','defaultTextFontName','Arial', ...
         'defaultLegendFontName','Arial');
ax3 = axes(fig3);
hold on;

yline(1, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1, 'HandleVisibility', 'off');

h_sup3 = gobjects(1, n_groups);
h_inf3 = gobjects(1, n_groups);

for g = 1:n_groups
    x_g   = cone_mean(g);
    x_sem = cone_sem(g);

    % WT uses black; DTR groups use Sup_color / Inf_color
    if strcmp(emp_groups(g).name, 'WT')
        col_s = wt_color;
        col_i = wt_color;
    else
        col_s = Sup_color;
        col_i = Inf_color;
    end

    % ── 270 deg (superior) ───────────────────────────────────────────────
    if x_sem > 0
        plot([x_g - x_sem, x_g + x_sem], [emp_y_sup(g), emp_y_sup(g)], ...
             '-', 'Color', col_s, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    end
    plot([x_g, x_g], [emp_y_sup(g) - emp_y_sup_sem(g), emp_y_sup(g) + emp_y_sup_sem(g)], ...
         '-', 'Color', col_s, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    h_sup3(g) = scatter(x_g, emp_y_sup(g), 80, col_s, marker_shapes{g}, 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.8);

    % ── 90 deg (inferior) ────────────────────────────────────────────────
    if x_sem > 0
        plot([x_g - x_sem, x_g + x_sem], [emp_y_inf(g), emp_y_inf(g)], ...
             '-', 'Color', col_i, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    end
    plot([x_g, x_g], [emp_y_inf(g) - emp_y_inf_sem(g), emp_y_inf(g) + emp_y_inf_sem(g)], ...
         '-', 'Color', col_i, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    h_inf3(g) = scatter(x_g, emp_y_inf(g), 80, col_i, marker_shapes{g}, 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.8);

    % Group label above the higher of the two points
    y_label = max(emp_y_sup(g) + emp_y_sup_sem(g), emp_y_inf(g) + emp_y_inf_sem(g)) + 0.04;
    text(x_g, y_label, grp_labels{g}, ...
         'FontSize', 8, 'FontWeight', 'bold', 'Color', [0.3 0.3 0.3], ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end

hold off;
xlabel('Mean cone loss (%)', 'FontSize', 12);
ylabel('Normalized OKR gain  (WT = 1)', 'FontSize', 12);
title({'Empirical OKR gain vs. cone loss', 'mean \pm SEM  |  WT = black  |  DTR: red = superior, blue = inferior'}, ...
      'FontWeight', 'normal', 'FontSize', 11);

% Color key as text annotations instead of legend
text(2, 1.02, 'WT', 'FontSize', 9, 'FontWeight', 'bold', 'Color', wt_color);
text(2, 0.97, 'Cone-DTR: \bullet red = superior (270\circ)', 'FontSize', 9, 'Color', Sup_color);
text(2, 0.92, 'Cone-DTR: \bullet blue = inferior (90\circ)',  'FontSize', 9, 'Color', Inf_color);

xlim([-5 75]);
ylim([0, max([emp_y_sup + emp_y_sup_sem, emp_y_inf + emp_y_inf_sem]) * 1.25]);
set(ax3, 'Box', 'off', 'TickDir', 'out', 'FontSize', 12, 'XTick', 0:20:100);
grid on;

exportgraphics(fig3, fullfile(save_dir,'empirical_okr_vs_cone_loss.png'), 'Resolution', 150);
fprintf('Figure 3 saved: empirical_okr_vs_cone_loss.png\n');
