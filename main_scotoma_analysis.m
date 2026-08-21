%% main_scotoma_analysis.m
% Simulated-scotoma vs. empirical cone-DTR OKR analysis.
%
% This is the single consolidated version of what was iteratively
% rewritten ~7 times in the original notes (each version added one
% feature: bootstrap panels -> OKR overlay -> normalization -> empirical
% overlay -> percentile test -> permutation test -> excluding WT from
% testing). Only the final, most complete logic is kept here.
%
% Panel 1 (bootstrap): superior_up   - inferior_up    vs scotoma_bins
% Panel 2 (bootstrap): inferior_down - superior_down  vs scotoma_bins
% Panel 3: normalized OKR gain (simulated mean+-SEM, WT=1) with empirical
%          DTR group overlays + two significance tests vs. the matched
%          simulated bins (percentile test on the bootstrap distribution,
%          and an independent permutation test). WT is used only as the
%          normalization reference and is excluded from significance
%          testing.

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

data = load_data();
S    = stats_helpers();

N_BOOT = 10000;
N_PERM = 10000;
CI_LO  = 2.5;
CI_HI  = 97.5;
rng(42);

%% ── Color definitions ────────────────────────────────────────────────────
wt_color   = [0,   0,   0  ];           % black for WT
cDTR_color = [23,  121, 119] / 256;     % teal for all cone-DTR groups
Sup_color  = [175, 68,  69 ] / 256;     % red for superior / 270 deg
Inf_color  = [0,   81,  136] / 256;     % blue for inferior / 90 deg
sim_fill   = [0.75 0.75 0.75];          % gray CI band for simulated
sim_line   = [0,   0,   0  ];           % black line for simulated median
scotoma_bins = data.scotoma_bins;
n_bins = numel(scotoma_bins);

%% ── Panels 1 & 2: bootstrap difference-by-bin ──────────────────────────
[med1, lo1, hi1] = S.bootstrap_diff_by_bin( ...
    data.scotoma_superior_up, data.scotoma_inferior_up, N_BOOT, CI_LO, CI_HI);

[med2, lo2, hi2] = S.bootstrap_diff_by_bin( ...
    data.scotoma_inferior_down, data.scotoma_superior_down, N_BOOT, CI_LO, CI_HI);

%% ── Panel 3 data prep: simulated OKR mean +- SEM, normalized 0-100% ────
okr_sup_mean_raw = mean(data.scotoma_OKR_superior, 1);
okr_sup_sem_raw  = std(data.scotoma_OKR_superior, 0, 1) / sqrt(size(data.scotoma_OKR_superior, 1));
okr_inf_mean_raw = mean(data.scotoma_OKR_inferior, 1);
okr_inf_sem_raw  = std(data.scotoma_OKR_inferior, 0, 1) / sqrt(size(data.scotoma_OKR_inferior, 1));

[okr_sup_mean, okr_sup_sem] = S.normalize_to_endpoints(okr_sup_mean_raw, okr_sup_sem_raw);
[okr_inf_mean, okr_inf_sem] = S.normalize_to_endpoints(okr_inf_mean_raw, okr_inf_sem_raw);

%% ── Empirical OKR groups, normalized to WT mean (WT -> 1) ──────────────
wt_sup_mean = mean(data.WT_OKR_superior);
wt_inf_mean = mean(data.WT_OKR_inferior);

emp_groups = {
    'WT',        data.WT_OKR_superior,        data.WT_OKR_inferior
    'DTR_30',    data.DTR_OKR_30_superior,    data.DTR_OKR_30_inferior
    'DTR_31_50', data.DTR_OKR_31_50_superior, data.DTR_OKR_31_50_inferior
    'DTR_50',    data.DTR_OKR_50_superior,    data.DTR_OKR_50_inferior
};
emp_x      = [0,  23.0359,  38.8566,  62.2219];  % measured mean cone loss per group (%)
                                                    % WT = 0 (no cone loss); DTR values from
                                                    % per-animal cone-loss data, 0% animal excluded
emp_x_half = [0,   3.8945,   1.7028,   2.0396];  % SEM of cone loss per group (%)
                                                    % DTR_30 n=5, DTR_31-50 n=9, DTR_50 n=7
grp_labels    = {'WT', 'DTR 30', 'DTR 31-50', 'DTR 50+'};
marker_shapes = {'o', 's', '^', 'd'};   % WT=circle, DTR_30=square, DTR_31_50=triangle, DTR_50=diamond

n_groups = size(emp_groups, 1);
emp_sup_mean = zeros(1, n_groups); emp_sup_sem = zeros(1, n_groups);
emp_inf_mean = zeros(1, n_groups); emp_inf_sem = zeros(1, n_groups);
for g = 1:n_groups
    sup_vals = emp_groups{g, 2};
    inf_vals = emp_groups{g, 3};
    emp_sup_mean(g) = mean(sup_vals) / wt_sup_mean;
    emp_sup_sem(g)  = (std(sup_vals) / sqrt(numel(sup_vals))) / wt_sup_mean;
    emp_inf_mean(g) = mean(inf_vals) / wt_inf_mean;
    emp_inf_sem(g)  = (std(inf_vals) / sqrt(numel(inf_vals))) / wt_inf_mean;
end

%% ── Bin-index ranges for matching DTR groups to simulated bins ─────────
% scotoma_bins = 0, 5, 15, 25, 35, 45, 55, 65, 75, 85, 95, 100  (idx 1-12)
bin_ranges.WT        = 1;     % 0%
bin_ranges.DTR_30    = 2:5;   % 5-25%  (covers lesion extent 1-30%)
bin_ranges.DTR_31_50 = 6:7;   % 35-45% (covers lesion extent 31-50%)
bin_ranges.DTR_50    = 8:12;  % 55-100% (covers lesion extent 51-100%)
range_names = {'WT','DTR_30','DTR_31_50','DTR_50'};

%% ── Bootstrap simulated-OKR distributions per bin (for testing) ────────
boot_okr_sup = S.bootstrap_mean_by_bin(data.scotoma_OKR_superior, N_BOOT) / wt_sup_mean;
boot_okr_inf = S.bootstrap_mean_by_bin(data.scotoma_OKR_inferior, N_BOOT) / wt_inf_mean;

% Collapse across each group's matched bins
boot_by_group_sup = struct();
boot_by_group_inf = struct();
for g = 1:numel(range_names)
    rn = range_names{g};
    boot_by_group_sup.(rn) = mean(boot_okr_sup(bin_ranges.(rn), :), 1);
    boot_by_group_inf.(rn) = mean(boot_okr_inf(bin_ranges.(rn), :), 1);
end

%% ── Significance testing: DTR groups only (WT = normalization ref) ─────
test_groups = {'DTR_30','DTR_31_50','DTR_50'};
p_percentile = struct();
p_permutation = struct();
obs_diff = struct();

for i = 1:numel(test_groups)
    gname = test_groups{i};
    gi = find(strcmp(emp_groups(:,1), gname));

    % superior
    p_percentile.([gname '_sup']) = S.percentile_test(boot_by_group_sup.(gname), emp_sup_mean(gi));
    sim_vals_sup = data.scotoma_OKR_superior(:, bin_ranges.(gname)) / wt_sup_mean;
    emp_vals_sup = emp_groups{gi, 2} / wt_sup_mean;
    p_permutation.([gname '_sup']) = S.permutation_test(emp_vals_sup, sim_vals_sup, N_PERM);
    obs_diff.([gname '_sup']) = emp_sup_mean(gi) - mean(sim_vals_sup(:));

    % inferior
    p_percentile.([gname '_inf']) = S.percentile_test(boot_by_group_inf.(gname), emp_inf_mean(gi));
    sim_vals_inf = data.scotoma_OKR_inferior(:, bin_ranges.(gname)) / wt_inf_mean;
    emp_vals_inf = emp_groups{gi, 3} / wt_inf_mean;
    p_permutation.([gname '_inf']) = S.permutation_test(emp_vals_inf, sim_vals_inf, N_PERM);
    obs_diff.([gname '_inf']) = emp_inf_mean(gi) - mean(sim_vals_inf(:));
end

%% ── Print results tables ────────────────────────────────────────────────
fprintf('\n── Percentile test: empirical DTR vs. simulated OKR distribution ──\n');
fprintf('(WT excluded: used as normalization reference)\n');
fprintf('%-20s  %8s  %8s  %8s  %8s\n', '', 'Sim mean', 'Emp mean', 'p-value', 'Sig');
for i = 1:numel(test_groups)
    gname = test_groups{i};
    gi = find(strcmp(emp_groups(:,1), gname));
    for cond = {'sup','inf'}
        key = [gname '_' cond{1}];
        if strcmp(cond{1}, 'sup')
            sim_mean = mean(boot_by_group_sup.(gname));
            emp_mean = emp_sup_mean(gi);
        else
            sim_mean = mean(boot_by_group_inf.(gname));
            emp_mean = emp_inf_mean(gi);
        end
        p = p_percentile.(key);
        fprintf('%-20s  %8.4f  %8.4f  %8.4f  %s\n', ...
            sprintf('%s (%s)', gname, cond{1}), sim_mean, emp_mean, p, S.sig_stars(p));
    end
end
fprintf('Significance: * p<0.05  ** p<0.01  *** p<0.001\n');

fprintf('\n── Permutation test: empirical DTR vs. simulated OKR (%d permutations) ──\n', N_PERM);
fprintf('(WT excluded: used as normalization reference)\n');
fprintf('%-20s  %8s  %8s  %8s\n', '', 'Obs diff', 'p-value', 'Sig');
for i = 1:numel(test_groups)
    gname = test_groups{i};
    for cond = {'sup','inf'}
        key = [gname '_' cond{1}];
        p = p_permutation.(key);
        fprintf('%-20s  %8.4f  %8.4f  %s\n', ...
            sprintf('%s (%s)', gname, cond{1}), obs_diff.(key), p, S.sig_stars(p));
    end
end
fprintf('Significance: * p<0.05  ** p<0.01  *** p<0.001\n');

fprintf('\n── Summary: both tests ──────────────────────────────────────────────\n');
fprintf('(WT = normalization reference; not tested)\n');
fprintf('%-20s  %8s  %8s  %8s  %8s\n', 'Group', 'Emp mean', 'Boot p', 'Perm p', 'Agree?');
for i = 1:numel(test_groups)
    gname = test_groups{i};
    gi = find(strcmp(emp_groups(:,1), gname));
    for cond = {'sup','inf'}
        key = [gname '_' cond{1}];
        if strcmp(cond{1}, 'sup'); emp_mean = emp_sup_mean(gi); else; emp_mean = emp_inf_mean(gi); end
        pp = p_percentile.(key); pm = p_permutation.(key);
        agree = 'yes'; if (pp < 0.05) ~= (pm < 0.05); agree = 'NO'; end
        fprintf('%-20s  %8.4f  %8.4f  %8.4f  %s\n', ...
            sprintf('%s (%s)', gname, cond{1}), emp_mean, pp, pm, agree);
    end
end
fprintf('\n');

%% ── Save results ─────────────────────────────────────────────────────────
results.bins  = scotoma_bins;
results.diff1 = struct('label','superior_up - inferior_up', 'median',med1','CI_lo',lo1','CI_hi',hi1');
results.diff2 = struct('label','inferior_down - superior_down', 'median',med2','CI_lo',lo2','CI_hi',hi2');
results.OKR   = struct('sup_mean',okr_sup_mean,'sup_sem',okr_sup_sem,'inf_mean',okr_inf_mean,'inf_sem',okr_inf_sem);
results.pvals = struct('percentile', p_percentile, 'permutation', p_permutation, 'obs_diff', obs_diff);
scotoma_boot_results = results;
fprintf('Done (%d bootstrap iterations, %d permutations). Results in scotoma_boot_results.\n', N_BOOT, N_PERM);

%% ── Plot ─────────────────────────────────────────────────────────────────
fig = figure('Name','Scotoma Analysis','NumberTitle','off', ...
       'Color','w','Position',[80 80 1400 440]);
set(fig, 'defaultAxesFontName', 'Arial', 'defaultTextFontName', 'Arial', ...
         'defaultLegendFontName', 'Arial');
x_fill = [scotoma_bins, fliplr(scotoma_bins)];

% Panel 1: superior_up - inferior_up
ax1 = subplot(1,3,1);
fill(x_fill, [lo1', fliplr(hi1')], sim_fill, 'FaceAlpha',0.4,'EdgeColor','none');
hold on;
plot(scotoma_bins, med1, '-o', 'Color',sim_line,'LineWidth',2, ...
     'MarkerFaceColor',sim_line,'MarkerSize',5);
yline(0,'--','Color',[0.45 0.45 0.45],'LineWidth',1.2);
hold off;
xlabel('Scotoma coverage (%)'); ylabel('Difference (deg)');
title({'Comparison 1','superior\_up  -  inferior\_up'}, 'FontWeight','normal','FontSize',11);
legend({'95% CI','Median','y = 0'},'Location','best','Box','off');
set(ax1,'Box','off','TickDir','out','FontSize',11,'XTick',scotoma_bins);
xtickangle(45); grid on;

% Panel 2: inferior_down - superior_down
ax2 = subplot(1,3,2);
fill(x_fill, [lo2', fliplr(hi2')], sim_fill, 'FaceAlpha',0.4,'EdgeColor','none');
hold on;
plot(scotoma_bins, med2, '-o', 'Color',sim_line,'LineWidth',2, ...
     'MarkerFaceColor',sim_line,'MarkerSize',5);
yline(0,'--','Color',[0.45 0.45 0.45],'LineWidth',1.2);
hold off;
xlabel('Scotoma coverage (%)'); ylabel('Difference (deg)');
title({'Comparison 2','inferior\_down  -  superior\_down'}, 'FontWeight','normal','FontSize',11);
legend({'95% CI','Median','y = 0'},'Location','best','Box','off');
set(ax2,'Box','off','TickDir','out','FontSize',11,'XTick',scotoma_bins);
xtickangle(45); grid on;

% Panel 3: normalized OKR gain, simulated + empirical, with significance
ax3 = subplot(1,3,3);
fill(x_fill, [okr_sup_mean - okr_sup_sem, fliplr(okr_sup_mean + okr_sup_sem)], ...
     sim_fill, 'FaceAlpha',0.3,'EdgeColor','none');
hold on;
fill(x_fill, [okr_inf_mean - okr_inf_sem, fliplr(okr_inf_mean + okr_inf_sem)], ...
     sim_fill, 'FaceAlpha',0.3,'EdgeColor','none');
h_sim_sup = plot(scotoma_bins, okr_sup_mean, '-', 'Color',Sup_color,'LineWidth',2);
h_sim_inf = plot(scotoma_bins, okr_inf_mean, '-', 'Color',Inf_color,'LineWidth',2);

for g = 1:numel(emp_x)
    pt_col = wt_color;
    if g > 1; pt_col = cDTR_color; end
    plot([emp_x(g), emp_x(g)], [emp_sup_mean(g)-emp_sup_sem(g), emp_sup_mean(g)+emp_sup_sem(g)], ...
         '-', 'Color', pt_col, 'LineWidth', 1.8);
    plot([emp_x(g)-emp_x_half(g), emp_x(g)+emp_x_half(g)], [emp_sup_mean(g), emp_sup_mean(g)], ...
         '-', 'Color', pt_col, 'LineWidth', 1.2);
end
h_emp_sup = gobjects(1, n_groups);
for g = 1:n_groups
    pt_col = wt_color; if g > 1; pt_col = cDTR_color; end
    h_emp_sup(g) = scatter(emp_x(g), emp_sup_mean(g), 60, pt_col, marker_shapes{g}, 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
end

for g = 1:numel(emp_x)
    pt_col = wt_color;
    if g > 1; pt_col = cDTR_color; end
    plot([emp_x(g), emp_x(g)], [emp_inf_mean(g)-emp_inf_sem(g), emp_inf_mean(g)+emp_inf_sem(g)], ...
         '-', 'Color', pt_col, 'LineWidth', 1.8);
    plot([emp_x(g)-emp_x_half(g), emp_x(g)+emp_x_half(g)], [emp_inf_mean(g), emp_inf_mean(g)], ...
         '-', 'Color', pt_col, 'LineWidth', 1.2);
end
h_emp_inf = gobjects(1, n_groups);
for g = 1:n_groups
    pt_col = wt_color; if g > 1; pt_col = cDTR_color; end
    h_emp_inf(g) = scatter(emp_x(g), emp_inf_mean(g), 60, pt_col, marker_shapes{g}, 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
end

% Group labels
y_offset = 0.04;
for g = 1:numel(emp_x)
    text(emp_x(g), max(emp_sup_mean(g), emp_inf_mean(g)) + max(emp_sup_sem(g), emp_inf_sem(g)) + y_offset, ...
         grp_labels{g}, 'FontSize', 8, 'HorizontalAlignment', 'center', 'Color', [0.3 0.3 0.3]);
end

% Significance asterisks (percentile test) above each tested group
for i = 1:numel(test_groups)
    gname = test_groups{i};
    gi = find(strcmp(emp_groups(:,1), gname));
    y_top = max(emp_sup_mean(gi) + emp_sup_sem(gi), emp_inf_mean(gi) + emp_inf_sem(gi));
    ast_sup = S.sig_stars(p_percentile.([gname '_sup']));
    ast_inf = S.sig_stars(p_percentile.([gname '_inf']));
    if ~isempty(ast_sup)
        text(emp_x(gi) - 1.5, y_top + 0.06, ast_sup, 'FontSize', 10, ...
             'Color', cDTR_color, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    end
    if ~isempty(ast_inf)
        text(emp_x(gi) + 1.5, y_top + 0.06, ast_inf, 'FontSize', 10, ...
             'Color', cDTR_color, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    end
end

yline(1,'--','Color',[0.45 0.45 0.45],'LineWidth',0.8);
hold off;
xlabel('Scotoma coverage / cone loss (%)'); ylabel('Normalized OKR gain  (WT = 1)');
title({'OKR gain (normalized to WT)', ...
       'simulated (scotoma %) + empirical (cone loss mean \pm SEM)'}, ...
       'FontWeight','normal','FontSize',11);
legend([h_sim_sup, h_sim_inf, h_emp_sup(1), h_emp_inf(1)], ...
       {'Simulated superior','Simulated inferior','Empirical superior','Empirical inferior'}, ...
       'Location','best','Box','off','FontSize',9);
set(ax3,'Box','off','TickDir','out','FontSize',11,'XTick',scotoma_bins);
xtickangle(45); grid on;

sgtitle(sprintf('Scotoma analysis  |  bootstrap n = %d, 95%% CI  |  permutation n = %d', N_BOOT, N_PERM), ...
        'FontSize',13,'FontWeight','bold');

save_dir = fullfile(pwd, 'figures');
if ~isfolder(save_dir); mkdir(save_dir); end
exportgraphics(fig, fullfile(save_dir, 'scotoma_analysis.png'), 'Resolution', 150);
fprintf('Figure saved as %s\n', fullfile(save_dir, 'scotoma_analysis.png'));

%% ── Separate OKR gain figures: Superior and Inferior ────────────────────
% The combined panel 3 above shows both conditions overlaid. The two
% figures below show each condition separately with matched y-axis scales.

% Compute shared y-limits across both conditions so the two figures are
% directly comparable. Include simulated curves +-SEM and empirical
% points +-SEM, plus a small padding factor.
all_y = [okr_sup_mean - okr_sup_sem, okr_sup_mean + okr_sup_sem, ...
         okr_inf_mean - okr_inf_sem, okr_inf_mean + okr_inf_sem, ...
         emp_sup_mean - emp_sup_sem,  emp_sup_mean + emp_sup_sem, ...
         emp_inf_mean - emp_inf_sem,  emp_inf_mean + emp_inf_sem];
y_pad   = 0.08 * (max(all_y) - min(all_y));
y_shared = [min(all_y) - y_pad,  max(all_y) + y_pad];

% ── Figure: Superior OKR gain ─────────────────────────────────────────────
fig_sup = figure('Name','OKR gain - Superior','NumberTitle','off', ...
         'Color','w','Position',[80 560 620 460]);
set(fig_sup, 'defaultAxesFontName','Arial','defaultTextFontName','Arial', ...
             'defaultLegendFontName','Arial');
ax_sup = axes(fig_sup);
hold on;

fill(x_fill, [okr_sup_mean - okr_sup_sem, fliplr(okr_sup_mean + okr_sup_sem)], ...
     sim_fill, 'FaceAlpha',0.4,'EdgeColor','none');
h_sim_sup2 = plot(scotoma_bins, okr_sup_mean, '-', 'Color',sim_line,'LineWidth',2);

for g = 1:numel(emp_x)
    pt_col = wt_color; if g > 1; pt_col = cDTR_color; end
    % Vertical SEM bar
    plot([emp_x(g), emp_x(g)], [emp_sup_mean(g)-emp_sup_sem(g), emp_sup_mean(g)+emp_sup_sem(g)], ...
         '-', 'Color', pt_col, 'LineWidth', 1.8);
    % Horizontal bar: ± SEM of measured cone loss
    plot([emp_x(g)-emp_x_half(g), emp_x(g)+emp_x_half(g)], [emp_sup_mean(g), emp_sup_mean(g)], ...
         '-', 'Color', pt_col, 'LineWidth', 1.2);
end
h_emp_sup2 = gobjects(1, n_groups);
for g = 1:n_groups
    pt_col = wt_color; if g > 1; pt_col = cDTR_color; end
    h_emp_sup2(g) = scatter(emp_x(g), emp_sup_mean(g), 60, pt_col, marker_shapes{g}, 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
end

% Group labels
for g = 1:numel(emp_x)
    text(emp_x(g), emp_sup_mean(g) + emp_sup_sem(g) + 0.04, grp_labels{g}, ...
         'FontSize', 8, 'HorizontalAlignment', 'center', 'Color', [0.3 0.3 0.3]);
end

% Significance asterisks (percentile test, DTR groups only)
for i = 1:numel(test_groups)
    gname = test_groups{i};
    gi = find(strcmp(emp_groups(:,1), gname));
    ast = S.sig_stars(p_percentile.([gname '_sup']));
    if ~isempty(ast)
        text(emp_x(gi), emp_sup_mean(gi) + emp_sup_sem(gi) + 0.10, ast, ...
             'FontSize', 10, 'Color', cDTR_color, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    end
end

yline(1,'--','Color',[0.45 0.45 0.45],'LineWidth',0.8);
hold off;
ylim(y_shared);
xlabel('Scotoma coverage / cone loss (%)');
ylabel('Normalized OKR gain  (WT = 1)');
title({'Superior OKR gain (normalized to WT)', ...
       'simulated (scotoma %) + empirical (cone loss mean \pm SEM)'}, ...
      'FontWeight','normal','FontSize',11);
legend([h_sim_sup2, h_emp_sup2(1)], {'Simulated superior','Empirical superior'}, ...
       'Location','best','Box','off','FontSize',9);
set(ax_sup,'Box','off','TickDir','out','FontSize',11,'XTick',scotoma_bins);
xtickangle(45); grid on;

exportgraphics(fig_sup, fullfile(save_dir, 'scotoma_okr_superior.png'), 'Resolution', 150);
fprintf('Figure saved as %s\n', fullfile(save_dir, 'scotoma_okr_superior.png'));

% ── Figure: Inferior OKR gain ─────────────────────────────────────────────
fig_inf = figure('Name','OKR gain - Inferior','NumberTitle','off', ...
         'Color','w','Position',[720 560 620 460]);
set(fig_inf, 'defaultAxesFontName','Arial','defaultTextFontName','Arial', ...
             'defaultLegendFontName','Arial');
ax_inf = axes(fig_inf);
hold on;

fill(x_fill, [okr_inf_mean - okr_inf_sem, fliplr(okr_inf_mean + okr_inf_sem)], ...
     sim_fill, 'FaceAlpha',0.4,'EdgeColor','none');
h_sim_inf2 = plot(scotoma_bins, okr_inf_mean, '-', 'Color',sim_line,'LineWidth',2);

for g = 1:numel(emp_x)
    pt_col = wt_color; if g > 1; pt_col = cDTR_color; end
    % Vertical SEM bar
    plot([emp_x(g), emp_x(g)], [emp_inf_mean(g)-emp_inf_sem(g), emp_inf_mean(g)+emp_inf_sem(g)], ...
         '-', 'Color', pt_col, 'LineWidth', 1.8);
    % Horizontal bar: ± SEM of measured cone loss
    plot([emp_x(g)-emp_x_half(g), emp_x(g)+emp_x_half(g)], [emp_inf_mean(g), emp_inf_mean(g)], ...
         '-', 'Color', pt_col, 'LineWidth', 1.2);
end
h_emp_inf2 = gobjects(1, n_groups);
for g = 1:n_groups
    pt_col = wt_color; if g > 1; pt_col = cDTR_color; end
    h_emp_inf2(g) = scatter(emp_x(g), emp_inf_mean(g), 60, pt_col, marker_shapes{g}, 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
end

% Group labels
for g = 1:numel(emp_x)
    text(emp_x(g), emp_inf_mean(g) + emp_inf_sem(g) + 0.04, grp_labels{g}, ...
         'FontSize', 8, 'HorizontalAlignment', 'center', 'Color', [0.3 0.3 0.3]);
end

% Significance asterisks (percentile test, DTR groups only)
for i = 1:numel(test_groups)
    gname = test_groups{i};
    gi = find(strcmp(emp_groups(:,1), gname));
    ast = S.sig_stars(p_percentile.([gname '_inf']));
    if ~isempty(ast)
        text(emp_x(gi), emp_inf_mean(gi) + emp_inf_sem(gi) + 0.10, ast, ...
             'FontSize', 10, 'Color', cDTR_color, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    end
end

yline(1,'--','Color',[0.45 0.45 0.45],'LineWidth',0.8);
hold off;
ylim(y_shared);
xlabel('Scotoma coverage / cone loss (%)');
ylabel('Normalized OKR gain  (WT = 1)');
title({'Inferior OKR gain (normalized to WT)', ...
       'simulated (scotoma %) + empirical (cone loss mean \pm SEM)'}, ...
      'FontWeight','normal','FontSize',11);
legend([h_sim_inf2, h_emp_inf2(1)], {'Simulated inferior','Empirical inferior'}, ...
       'Location','best','Box','off','FontSize',9);
set(ax_inf,'Box','off','TickDir','out','FontSize',11,'XTick',scotoma_bins);
xtickangle(45); grid on;

exportgraphics(fig_inf, fullfile(save_dir, 'scotoma_okr_inferior.png'), 'Resolution', 150);
fprintf('Figure saved as %s\n', fullfile(save_dir, 'scotoma_okr_inferior.png'));