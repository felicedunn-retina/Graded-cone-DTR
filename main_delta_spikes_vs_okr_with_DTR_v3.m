%% plot_delta_spikes_vs_okr_teal.m
% Same two-panel scatter plot as main_delta_spikes_vs_okr_with_DTR.m but
% with a simplified, publication-ready color scheme:
%   - Simulated scotoma bins: black markers, gray SEM bars, gray labels
%   - Regression line: light gray
%   - Gray shading above/below the simulated curve
%   - WT empirical point: black
%   - Cone-DTR empirical points (DTR_30, DTR_31_50, DTR_50): teal
%
% Color scheme:
%   wt_color   = [0, 0, 0]           black
%   cDTR_color = [23, 121, 119]/256  teal
%
% All data processing (normalization, bootstrap, significance) is identical
% to main_delta_spikes_vs_okr_with_DTR.m.
%
% Requires: load_data.m, stats_helpers.m (same folder)

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

data = load_data();
S    = stats_helpers();

n_bins = numel(data.scotoma_bins);
N_BOOT = 10000;
N_PERM = 10000;
rng(42);

%% ── Color definitions ────────────────────────────────────────────────────
wt_color   = [0,   0,   0  ];
cDTR_color = [23,  121, 119] / 256;
sim_col    = [0,   0,   0  ];           % black for simulated bins
sim_col_lt = [0.65 0.65 0.65];          % light gray for SEM bars and labels
reg_col    = [0.75 0.75 0.75];          % gray regression line

%% ── Simulated scotoma: x-axis bin means +- SEM of delta spikes ──────────
x1_mean = mean(data.scotoma_superior_up,   1) - mean(data.scotoma_inferior_up,   1);
x1_sem  = sqrt((std(data.scotoma_superior_up, 0,1).^2 / size(data.scotoma_superior_up, 1)) + ...
               (std(data.scotoma_inferior_up, 0,1).^2 / size(data.scotoma_inferior_up, 1)));

x2_mean = mean(data.scotoma_inferior_down, 1) - mean(data.scotoma_superior_down, 1);
x2_sem  = sqrt((std(data.scotoma_inferior_down, 0,1).^2 / size(data.scotoma_inferior_down, 1)) + ...
               (std(data.scotoma_superior_down, 0,1).^2 / size(data.scotoma_superior_down, 1)));

%% ── Simulated scotoma: y-axis bin means +- SEM of OKR gain, normalized ──
y1_mean_raw = mean(data.scotoma_OKR_superior, 1);
y1_sem_raw  = std(data.scotoma_OKR_superior, 0, 1) / sqrt(size(data.scotoma_OKR_superior, 1));
y2_mean_raw = mean(data.scotoma_OKR_inferior, 1);
y2_sem_raw  = std(data.scotoma_OKR_inferior, 0, 1) / sqrt(size(data.scotoma_OKR_inferior, 1));

[y1_mean, y1_sem] = S.normalize_to_endpoints(y1_mean_raw, y1_sem_raw);
[y2_mean, y2_sem] = S.normalize_to_endpoints(y2_mean_raw, y2_sem_raw);

%% ── Linear regression ────────────────────────────────────────────────────
p1   = polyfit(x1_mean(:), y1_mean(:), 1);
r2_1 = 1 - sum((y1_mean(:) - polyval(p1,x1_mean(:))).^2) / ...
           sum((y1_mean(:) - mean(y1_mean(:))).^2);

p2   = polyfit(x2_mean(:), y2_mean(:), 1);
r2_2 = 1 - sum((y2_mean(:) - polyval(p2,x2_mean(:))).^2) / ...
           sum((y2_mean(:) - mean(y2_mean(:))).^2);

%% ── Empirical groups ─────────────────────────────────────────────────────
emp_groups = struct( ...
    'name',    {'WT',              'DTR_30',              'DTR_31_50',              'DTR_50'}, ...
    'Sup270',  {data.WT_Superior_270, data.DTR_30_Superior_270, data.DTR_31_50_Superior_270, data.DTR_50_Superior_270}, ...
    'Inf270',  {data.WT_Inferior_270, data.DTR_30_Inferior_270, data.DTR_31_50_Inferior_270, data.DTR_50_Inferior_270}, ...
    'Sup90',   {data.WT_Superior_90,  data.DTR_30_Superior_90,  data.DTR_31_50_Superior_90,  data.DTR_50_Superior_90}, ...
    'Inf90',   {data.WT_Inferior_90,  data.DTR_30_Inferior_90,  data.DTR_31_50_Inferior_90,  data.DTR_50_Inferior_90}, ...
    'OKR_sup', {data.WT_OKR_superior, data.DTR_OKR_30_superior, data.DTR_OKR_31_50_superior, data.DTR_OKR_50_superior}, ...
    'OKR_inf', {data.WT_OKR_inferior, data.DTR_OKR_30_inferior, data.DTR_OKR_31_50_inferior, data.DTR_OKR_50_inferior} ...
);
n_groups    = numel(emp_groups);
wt_idx      = find(strcmp({emp_groups.name}, 'WT'));
marker_shapes = {'o','s','^','d'};

wt_sup_mean = mean(data.WT_OKR_superior);
wt_inf_mean = mean(data.WT_OKR_inferior);

emp_x1 = zeros(1,n_groups); emp_x1_ci = zeros(2,n_groups);
emp_x2 = zeros(1,n_groups); emp_x2_ci = zeros(2,n_groups);
emp_y1 = zeros(1,n_groups); emp_y1_sem = zeros(1,n_groups);
emp_y2 = zeros(1,n_groups); emp_y2_sem = zeros(1,n_groups);
emp_x1_boot = cell(1,n_groups);
emp_x2_boot = cell(1,n_groups);

for g = 1:n_groups
    grp  = emp_groups(g);
    r270 = S.bootstrap_delta_medians(grp.Sup270, grp.Inf270, N_BOOT, 'A_minus_B');
    r90  = S.bootstrap_delta_medians(grp.Sup90,  grp.Inf90,  N_BOOT, 'B_minus_A');
    emp_x1(g)      = r270.boot_delta_median;
    emp_x1_ci(:,g) = r270.ci(:);
    emp_x2(g)      = r90.boot_delta_median;
    emp_x2_ci(:,g) = r90.ci(:);
    emp_x1_boot{g} = r270.boot_delta;
    emp_x2_boot{g} = r90.boot_delta;
    emp_y1(g)      = mean(grp.OKR_sup) / wt_sup_mean;
    emp_y1_sem(g)  = (std(grp.OKR_sup) / sqrt(numel(grp.OKR_sup))) / wt_sup_mean;
    emp_y2(g)      = mean(grp.OKR_inf) / wt_inf_mean;
    emp_y2_sem(g)  = (std(grp.OKR_inf) / sqrt(numel(grp.OKR_inf))) / wt_inf_mean;
end

%% ── Normalize x-axis: anchor WT to simulated 0% bin ─────────────────────
k1 = x1_mean(1) / emp_x1(wt_idx);
k2 = x2_mean(1) / emp_x2(wt_idx);
emp_x1 = emp_x1 * k1;  emp_x1_ci = emp_x1_ci * k1;
emp_x2 = emp_x2 * k2;  emp_x2_ci = emp_x2_ci * k2;
for g = 1:n_groups
    emp_x1_boot{g} = emp_x1_boot{g} * k1;
    emp_x2_boot{g} = emp_x2_boot{g} * k2;
end

%% ── Significance testing (DTR only, WT excluded) ─────────────────────────
bin_ranges.DTR_30    = 2:5;
bin_ranges.DTR_31_50 = 6:7;
bin_ranges.DTR_50    = 8:12;
test_names = {'DTR_30','DTR_31_50','DTR_50'};

boot_okr_sup_raw  = S.bootstrap_mean_by_bin(data.scotoma_OKR_superior, N_BOOT);
boot_okr_inf_raw  = S.bootstrap_mean_by_bin(data.scotoma_OKR_inferior, N_BOOT);
sup_v0 = y1_mean_raw(1); sup_v100 = y1_mean_raw(end); sup_rng = sup_v0 - sup_v100;
inf_v0 = y2_mean_raw(1); inf_v100 = y2_mean_raw(end); inf_rng = inf_v0 - inf_v100;
boot_okr_sup_norm = (boot_okr_sup_raw - sup_v100) / sup_rng;
boot_okr_inf_norm = (boot_okr_inf_raw - inf_v100) / inf_rng;

sig_results = struct();
for i = 1:numel(test_names)
    gname = test_names{i};
    gi    = find(strcmp({emp_groups.name}, gname));
    bins  = bin_ranges.(gname);

    p_pct_x1  = S.percentile_test(emp_x1_boot{gi}, mean(x1_mean(bins)));
    p_perm_x1 = S.permutation_test(emp_x1_boot{gi}, x1_mean(bins)', N_PERM);
    p_pct_x2  = S.percentile_test(emp_x2_boot{gi}, mean(x2_mean(bins)));
    p_perm_x2 = S.permutation_test(emp_x2_boot{gi}, x2_mean(bins)', N_PERM);

    boot_y1   = mean(boot_okr_sup_norm(bins,:), 1);
    boot_y2   = mean(boot_okr_inf_norm(bins,:), 1);
    p_pct_y1  = S.percentile_test(boot_y1, emp_y1(gi));
    p_pct_y2  = S.percentile_test(boot_y2, emp_y2(gi));

    sig_results.(gname).x1 = struct('p_pct',p_pct_x1,'p_perm',p_perm_x1);
    sig_results.(gname).x2 = struct('p_pct',p_pct_x2,'p_perm',p_perm_x2);
    sig_results.(gname).y1 = struct('p_pct',p_pct_y1);
    sig_results.(gname).y2 = struct('p_pct',p_pct_y2);
end

%% ── Helper: draw one panel into the current axes ─────────────────────────
% Called once per figure below with the relevant data vectors.

save_dir = fullfile(pwd, 'figures');
if ~isfolder(save_dir); mkdir(save_dir); end

panels = { ...
    x1_mean, x1_sem, y1_mean, y1_sem, emp_x1, emp_x1_ci, emp_y1, emp_y1_sem, ...
    p1, r2_1, ...
    '\Delta spikes  (Superior_{270} - Inferior_{270}), WT-anchored to sim 0%', ...
    'Superior - Inferior (270\circ)', ...
    'x1', 'y1', ...
    'delta_spikes_vs_okr_teal_270.png'; ...
    ...
    x2_mean, x2_sem, y2_mean, y2_sem, emp_x2, emp_x2_ci, emp_y2, emp_y2_sem, ...
    p2, r2_2, ...
    '\Delta spikes  (Inferior_{90} - Superior_{90}), WT-anchored to sim 0%', ...
    'Inferior - Superior (90\circ)', ...
    'x2', 'y2', ...
    'delta_spikes_vs_okr_teal_90.png' ...
};

for panel = 1:2
    x_mean      = panels{panel, 1};
    x_sem_v     = panels{panel, 2};
    y_mean      = panels{panel, 3};
    y_sem_v     = panels{panel, 4};
    emp_x       = panels{panel, 5};
    emp_x_ci    = panels{panel, 6};
    emp_y       = panels{panel, 7};
    emp_y_sem_v = panels{panel, 8};
    p_coef      = panels{panel, 9};
    r2_val      = panels{panel,10};
    xlbl        = panels{panel,11};
    ttl         = panels{panel,12};
    sig_x_field = panels{panel,13};
    sig_y_field = panels{panel,14};
    fname       = panels{panel,15};

    fig = figure('Name', ttl, 'NumberTitle','off', ...
           'Color','w','Position',[80 + (panel-1)*580, 80, 560, 500]);
    set(fig,'defaultAxesFontName','Arial','defaultTextFontName','Arial', ...
            'defaultLegendFontName','Arial');
    ax = axes(fig);
    hold on;

    % ── Axis limits ───────────────────────────────────────────────────────
    x_all = [x_mean, emp_x];
    y_all = [y_mean, emp_y - emp_y_sem_v, emp_y + emp_y_sem_v];
    x_lo  = min(x_all) - 0.1*(max(x_all)-min(x_all));
    x_hi  = max(x_all) + 0.1*(max(x_all)-min(x_all));
    y_lo  = min(y_all) - 0.12*(max(y_all)-min(y_all));
    y_hi  = max(y_all) + 0.12*(max(y_all)-min(y_all));
    xlim([x_lo, x_hi]);
    ylim([y_lo, y_hi]);

    % ── Gray shading above/below simulated curve ──────────────────────────
    x_rng = linspace(x_lo, x_hi, 300);
    [x_srt, si] = sort(x_mean);
    y_srt    = y_mean(si);
    y_interp = interp1(x_srt, y_srt, x_rng, 'linear', 'extrap');
    fill([x_rng, fliplr(x_rng)], [y_interp, fliplr(y_hi*ones(size(x_rng)))], ...
         [0.35 0.35 0.35], 'FaceAlpha', 0.14, 'EdgeColor', 'none');
    fill([x_rng, fliplr(x_rng)], [y_interp, fliplr(y_lo*ones(size(x_rng)))], ...
         [0.92 0.92 0.92], 'FaceAlpha', 0.14, 'EdgeColor', 'none');

    % ── Regression line (gray) ────────────────────────────────────────────
    plot(x_rng, polyval(p_coef, x_rng), '-', 'Color', reg_col, 'LineWidth', 1.5);

    % ── Reference lines ───────────────────────────────────────────────────
    xline(0, '--', 'Color', [0.65 0.65 0.65], 'LineWidth', 0.8);
    xline(x_mean(1), ':', 'sim 0% = WT', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, ...
          'LabelVerticalAlignment','bottom','LabelHorizontalAlignment','left', ...
          'FontSize',7.5,'FontName','Arial');
    yline(0, '--', 'Color', [0.65 0.65 0.65], 'LineWidth', 0.8);
    yline(1, ':',  'Color', [0.65 0.65 0.65], 'LineWidth', 0.8);

    % ── Simulated bins (black markers, gray SEM bars, gray labels) ────────
    for b = 1:n_bins
        plot([x_mean(b)-x_sem_v(b), x_mean(b)+x_sem_v(b)], [y_mean(b), y_mean(b)], ...
             '-', 'Color', sim_col_lt, 'LineWidth', 1.0);
        plot([x_mean(b), x_mean(b)], [y_mean(b)-y_sem_v(b), y_mean(b)+y_sem_v(b)], ...
             '-', 'Color', sim_col_lt, 'LineWidth', 1.0);
    end
    scatter(x_mean, y_mean, 40, sim_col, 'filled', 'MarkerEdgeColor', 'none');
    for b = 1:n_bins
        text(x_mean(b), y_mean(b) - y_sem_v(b) - 0.015, ...
             sprintf('%g%%', data.scotoma_bins(b)), ...
             'FontSize', 6, 'Color', sim_col_lt, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    end

    % ── Empirical points (WT: black, DTR: teal) ───────────────────────────
    for g = 1:n_groups
        if strcmp(emp_groups(g).name, 'WT')
            pt_col = wt_color;
        else
            pt_col = cDTR_color;
        end
        plot(emp_x_ci(:,g), [emp_y(g), emp_y(g)], '-', 'Color', pt_col, 'LineWidth', 1.6);
        plot([emp_x(g), emp_x(g)], [emp_y(g)-emp_y_sem_v(g), emp_y(g)+emp_y_sem_v(g)], ...
             '-', 'Color', pt_col, 'LineWidth', 1.6);
        scatter(emp_x(g), emp_y(g), 90, pt_col, marker_shapes{g}, 'filled', ...
                'MarkerEdgeColor', 'k', 'LineWidth', 0.8);

        lbl = strrep(emp_groups(g).name,'_','\_');
        if ~strcmp(emp_groups(g).name,'WT') && isfield(sig_results, emp_groups(g).name)
            sr = sig_results.(emp_groups(g).name);
            sx = S.sig_stars(sr.(sig_x_field).p_pct);
            sy = S.sig_stars(sr.(sig_y_field).p_pct);
            if ~isempty(sx) || ~isempty(sy)
                lbl = sprintf('%s (x%s y%s)', lbl, sx, sy);
            end
        end
        text(emp_x(g), emp_y(g) + emp_y_sem_v(g) + 0.04, lbl, ...
             'FontSize', 8, 'FontWeight', 'bold', 'Color', pt_col, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end

    hold off;
    xlabel(xlbl, 'FontSize', 10.5);
    ylabel('Normalized OKR gain  (simulated: 0%=1, 100%=0  |  empirical: WT=1)', 'FontSize', 9.5);
    title({ttl, ...
           sprintf('x: bootstrap median \\pm 95%% CI (n=%d), WT-anchored  |  y: mean \\pm SEM', N_BOOT)}, ...
          'FontWeight', 'normal', 'FontSize', 10.5);
    text(0.03, 0.95, sprintf('Simulated R^2 = %.3f', r2_val), 'Units', 'normalized', ...
         'FontSize', 9, 'Color', [0.3 0.3 0.3], 'FontWeight', 'bold');
    set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 11);
    grid on;

    exportgraphics(fig, fullfile(save_dir, fname), 'Resolution', 150);
    fprintf('Figure saved as %s\n', fullfile(save_dir, fname));
end

%% ── Local helper ─────────────────────────────────────────────────────────
function out = color_lighten(rgb)
out = min(rgb + (1 - rgb) * 0.35, 1);
end