%% main_scotoma_delta_spikes.m
% Simulated-scotoma bootstrap delta panels with empirical WT/cone-DTR
% delta-spike overlays.
%
% Produces two separate figures (270 and 90 conventions):
%   Panel 1 (both figures): bootstrap CI band of simulated delta spikes
%            vs. scotoma coverage (%, x-axis)
%   Empirical overlay: bootstrapped median +- 95% CI of delta spikes for
%            WT, DTR_30, DTR_31_50, DTR_50, plotted at their measured mean
%            cone loss +- SEM on the x-axis
%
% Delta conventions (matching main_scotoma_analysis.m):
%   270 deg: Superior - Inferior   (upward motion)
%    90 deg: Inferior - Superior   (downward motion)
%
% Significance testing (DTR groups only, WT is the reference):
%   Percentile test + permutation test comparing each DTR group's
%   bootstrap delta distribution against the matched simulated bin range.

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

data   = load_data();
S      = stats_helpers();

N_BOOT = 10000;
N_PERM = 10000;
CI_LO  = 2.5;
CI_HI  = 97.5;
rng(42);

%% ── Color definitions ────────────────────────────────────────────────────
wt_color   = [0,   0,   0  ];           % black for WT
cDTR_color = [23,  121, 119] / 256;     % teal for all cone-DTR groups
sim_line   = [0,   0,   0  ];           % black for simulated median line
sim_fill   = [0.75 0.75 0.75];          % gray for simulated CI band

scotoma_bins = data.scotoma_bins;
n_bins       = numel(scotoma_bins);

%% ── Simulated scotoma: bootstrap delta CI bands ─────────────────────────
% 270: superior_up - inferior_up
[med1, lo1, hi1] = S.bootstrap_diff_by_bin( ...
    data.scotoma_superior_up, data.scotoma_inferior_up, N_BOOT, CI_LO, CI_HI);

% 90: inferior_down - superior_down
[med2, lo2, hi2] = S.bootstrap_diff_by_bin( ...
    data.scotoma_inferior_down, data.scotoma_superior_down, N_BOOT, CI_LO, CI_HI);

%% ── Empirical groups: bootstrapped delta spikes ──────────────────────────
% x-axis: mean cone loss +- SEM (measured, 0% animal excluded)
emp_x      = [0,  23.0359,  38.8566,  62.2219];  % mean cone loss (%)
emp_x_half = [0,   3.8945,   1.7028,   2.0396];  % SEM of cone loss (%)
grp_labels = {'WT', 'DTR 30', 'DTR 31-50', 'DTR 50+'};
marker_shapes = {'o','s','^','d'};

% Define physiology vectors for each group
phys_groups = struct( ...
    'name',   {'WT',          'DTR_30',          'DTR_31_50',          'DTR_50'}, ...
    'Sup270', {data.WT_Superior_270, data.DTR_30_Superior_270, data.DTR_31_50_Superior_270, data.DTR_50_Superior_270}, ...
    'Inf270', {data.WT_Inferior_270, data.DTR_30_Inferior_270, data.DTR_31_50_Inferior_270, data.DTR_50_Inferior_270}, ...
    'Sup90',  {data.WT_Superior_90,  data.DTR_30_Superior_90,  data.DTR_31_50_Superior_90,  data.DTR_50_Superior_90}, ...
    'Inf90',  {data.WT_Inferior_90,  data.DTR_30_Inferior_90,  data.DTR_31_50_Inferior_90,  data.DTR_50_Inferior_90} ...
);
n_groups = numel(phys_groups);

% Bootstrap delta for each group, both conventions
emp_delta1      = zeros(1, n_groups);  % 270: median
emp_delta1_ci   = zeros(2, n_groups);  % 270: [lo; hi]
emp_delta1_boot = cell(1, n_groups);   % 270: full distribution

emp_delta2      = zeros(1, n_groups);  % 90: median
emp_delta2_ci   = zeros(2, n_groups);
emp_delta2_boot = cell(1, n_groups);

fprintf('── Empirical bootstrap delta statistics ─────────────────────────────\n');
fprintf('%-12s  %12s  %22s  %12s  %22s\n', 'Group', '270 median', '270 95% CI', '90 median', '90 95% CI');

for g = 1:n_groups
    grp = phys_groups(g);
    r270 = S.bootstrap_delta_medians(grp.Sup270, grp.Inf270, N_BOOT, 'A_minus_B');
    r90  = S.bootstrap_delta_medians(grp.Sup90,  grp.Inf90,  N_BOOT, 'B_minus_A');

    emp_delta1(g)      = r270.boot_delta_median;
    emp_delta1_ci(:,g) = r270.ci(:);
    emp_delta1_boot{g} = r270.boot_delta;

    emp_delta2(g)      = r90.boot_delta_median;
    emp_delta2_ci(:,g) = r90.ci(:);
    emp_delta2_boot{g} = r90.boot_delta;

    fprintf('%-12s  %12.3f  [%6.3f, %6.3f]  %12.3f  [%6.3f, %6.3f]\n', ...
        grp.name, emp_delta1(g), emp_delta1_ci(1,g), emp_delta1_ci(2,g), ...
                  emp_delta2(g), emp_delta2_ci(1,g), emp_delta2_ci(2,g));
end

%% ── Normalize empirical deltas: anchor WT to simulated 0% bin ───────────
% Scale factor k satisfies: WT_delta * k = simulated_delta_at_0%_scotoma
% med1(1) and med2(1) are the simulated bootstrap medians at the 0% bin.
% The same k is applied to all groups (WT, DTR_30, DTR_31_50, DTR_50),
% their CI bounds, and their full bootstrap distributions so that
% significance testing also runs in the normalized space.
wt_idx = find(strcmp({phys_groups.name}, 'WT'));

k1 = med1(1) / emp_delta1(wt_idx);   % 270 scale factor
k2 = med2(1) / emp_delta2(wt_idx);   % 90 scale factor

emp_delta1      = emp_delta1    * k1;
emp_delta1_ci   = emp_delta1_ci * k1;
emp_delta2      = emp_delta2    * k2;
emp_delta2_ci   = emp_delta2_ci * k2;
for g = 1:n_groups
    emp_delta1_boot{g} = emp_delta1_boot{g} * k1;
    emp_delta2_boot{g} = emp_delta2_boot{g} * k2;
end

fprintf('\n── X-axis normalization (WT anchored to simulated 0%% scotoma bin) ──\n');
fprintf('  270: sim 0%% median = %.4f, raw WT median = %.4f, k1 = %.4f\n', ...
        med1(1), emp_delta1(wt_idx)/k1, k1);
fprintf('  90:  sim 0%% median = %.4f, raw WT median = %.4f, k2 = %.4f\n', ...
        med2(1), emp_delta2(wt_idx)/k2, k2);
fprintf('\n%-12s  %14s  %22s  %14s  %22s\n', 'Group', '270 (norm)', '270 95% CI (norm)', '90 (norm)', '90 95% CI (norm)');
for g = 1:n_groups
    fprintf('%-12s  %14.3f  [%6.3f, %6.3f]  %14.3f  [%6.3f, %6.3f]\n', ...
        phys_groups(g).name, emp_delta1(g), emp_delta1_ci(1,g), emp_delta1_ci(2,g), ...
                             emp_delta2(g), emp_delta2_ci(1,g), emp_delta2_ci(2,g));
end

%% ── Significance: DTR delta vs. matched simulated bins ──────────────────
% Bin-index ranges matching DTR lesion extent to scotoma coverage bins
% scotoma_bins = 0, 5, 15, 25, 35, 45, 55, 65, 75, 85, 95, 100 (idx 1-12)
bin_ranges.DTR_30    = 2:5;   % 5-25%
bin_ranges.DTR_31_50 = 6:7;   % 35-45%
bin_ranges.DTR_50    = 8:12;  % 55-100%
test_groups = {'DTR_30','DTR_31_50','DTR_50'};

p_pct1  = struct(); p_perm1 = struct();  % 270
p_pct2  = struct(); p_perm2 = struct();  % 90

fprintf('\n── Significance: DTR delta spikes vs. matched simulated bins ────────\n');
fprintf('(WT excluded: reference group)\n');
fprintf('%-12s  %-6s  %10s  %10s  %10s  %10s  %10s\n', ...
        'Group','Conv','Emp med','Sim mean','Pctile p','Perm p','Sig');

for i = 1:numel(test_groups)
    gname = test_groups{i};
    gi    = find(strcmp({phys_groups.name}, gname));
    bins  = bin_ranges.(gname);

    % 270: compare empirical bootstrap distribution to simulated bin means
    sim_vals1 = med1(bins)';          % simulated bootstrap medians at matched bins
    p_pct1.(gname)  = S.percentile_test(emp_delta1_boot{gi}, mean(sim_vals1));
    p_perm1.(gname) = S.permutation_test(emp_delta1_boot{gi}, sim_vals1, N_PERM);

    % 90
    sim_vals2 = med2(bins)';
    p_pct2.(gname)  = S.percentile_test(emp_delta2_boot{gi}, mean(sim_vals2));
    p_perm2.(gname) = S.permutation_test(emp_delta2_boot{gi}, sim_vals2, N_PERM);

    agree1 = 'yes'; if (p_pct1.(gname)<0.05) ~= (p_perm1.(gname)<0.05); agree1='NO'; end
    agree2 = 'yes'; if (p_pct2.(gname)<0.05) ~= (p_perm2.(gname)<0.05); agree2='NO'; end

    fprintf('%-12s  %-6s  %10.3f  %10.3f  %10.4f  %10.4f  %s (agree: %s)\n', ...
        gname, '270', emp_delta1(gi), mean(sim_vals1), p_pct1.(gname), p_perm1.(gname), ...
        S.sig_stars(p_pct1.(gname)), agree1);
    fprintf('%-12s  %-6s  %10.3f  %10.3f  %10.4f  %10.4f  %s (agree: %s)\n', ...
        gname, '90',  emp_delta2(gi), mean(sim_vals2), p_pct2.(gname), p_perm2.(gname), ...
        S.sig_stars(p_pct2.(gname)), agree2);
end
fprintf('Significance: * p<0.05  ** p<0.01  *** p<0.001\n\n');

%% ── Shared y-axis limits across both figures ─────────────────────────────
all_y = [lo1', hi1', lo2', hi2', ...
         emp_delta1 - (emp_delta1 - emp_delta1_ci(1,:)), ...
         emp_delta1_ci(2,:), ...
         emp_delta2 - (emp_delta2 - emp_delta2_ci(1,:)), ...
         emp_delta2_ci(2,:)];
y_pad    = 0.1 * (max(all_y) - min(all_y));
y_shared = [min(all_y) - y_pad,  max(all_y) + y_pad];

save_dir = fullfile(pwd, 'figures');
if ~isfolder(save_dir); mkdir(save_dir); end
x_fill = [scotoma_bins, fliplr(scotoma_bins)];

%% ── Figure 1: 270° — Superior minus Inferior ────────────────────────────
fig1 = figure('Name','Delta spikes 270 - scotoma + DTR','NumberTitle','off', ...
       'Color','w','Position',[80 80 680 500]);
set(fig1,'defaultAxesFontName','Arial','defaultTextFontName','Arial', ...
         'defaultLegendFontName','Arial');
ax1 = axes(fig1);
hold on;

% Simulated CI band + median line
fill(x_fill, [lo1', fliplr(hi1')], sim_fill, 'FaceAlpha',0.4,'EdgeColor','none');
h_sim1 = plot(scotoma_bins, med1, '-', 'Color',sim_line,'LineWidth',2);
yline(0,'--','Color',[0.55 0.55 0.55],'LineWidth',1);
xline(emp_x(wt_idx), ':', 'sim 0% = WT', 'Color',[0.5 0.5 0.5],'LineWidth',1, ...
      'LabelVerticalAlignment','bottom','LabelHorizontalAlignment','left', ...
      'FontSize',7.5,'FontName','Arial');

h_emp1 = gobjects(1, n_groups);
for g = 1:n_groups
    pt_col = wt_color;
    if ~strcmp(phys_groups(g).name, 'WT')
        pt_col = cDTR_color;
    end
    % Horizontal: cone loss SEM
    plot([emp_x(g)-emp_x_half(g), emp_x(g)+emp_x_half(g)], ...
         [emp_delta1(g), emp_delta1(g)], '-', 'Color',pt_col,'LineWidth',1.4);
    % Vertical: bootstrap 95% CI
    plot([emp_x(g), emp_x(g)], emp_delta1_ci(:,g)', '-', 'Color',pt_col,'LineWidth',1.4);
    h_emp1(g) = scatter(emp_x(g), emp_delta1(g), 80, pt_col, marker_shapes{g}, 'filled', ...
        'MarkerEdgeColor','k','LineWidth',0.8);
    text(emp_x(g), emp_delta1_ci(2,g) + y_pad*0.4, grp_labels{g}, ...
         'FontSize',8,'FontWeight','bold','Color',pt_col, ...
         'HorizontalAlignment','center','VerticalAlignment','bottom');
end

% Significance asterisks above each tested DTR group
for i = 1:numel(test_groups)
    gname = test_groups{i};
    gi = find(strcmp({phys_groups.name}, gname));
    ast = S.sig_stars(p_pct1.(gname));
    if ~isempty(ast)
        text(emp_x(gi), emp_delta1_ci(2,gi) + y_pad*0.9, ast, ...
             'FontSize',11,'Color',cDTR_color,'HorizontalAlignment','center','FontWeight','bold');
    end
end

hold off;
ylim(y_shared);
xlabel('Scotoma coverage / cone loss (%)');
ylabel('\Delta spikes (Superior_{270} - Inferior_{270}), WT-normalized');
title({'270\circ: Superior - Inferior delta spikes', ...
       'simulated + empirical (WT anchored to sim 0%; DTR relative to WT)'}, ...
      'FontWeight','normal','FontSize',10.5);
legend([h_sim1, h_emp1], [{'Simulated (median, 95% CI)'}, grp_labels], ...
       'Location','northeast','Box','off','FontSize',8,'NumColumns',2);
set(ax1,'Box','off','TickDir','out','FontSize',11,'XTick',scotoma_bins);
xtickangle(45); grid on;

exportgraphics(fig1, fullfile(save_dir,'scotoma_delta_spikes_270.png'),'Resolution',150);
fprintf('Figure saved as %s\n', fullfile(save_dir,'scotoma_delta_spikes_270.png'));

%% ── Figure 2: 90° — Inferior minus Superior ─────────────────────────────
fig2 = figure('Name','Delta spikes 90 - scotoma + DTR','NumberTitle','off', ...
       'Color','w','Position',[780 80 680 500]);
set(fig2,'defaultAxesFontName','Arial','defaultTextFontName','Arial', ...
         'defaultLegendFontName','Arial');
ax2 = axes(fig2);
hold on;

% Simulated CI band + median line
fill(x_fill, [lo2', fliplr(hi2')], sim_fill, 'FaceAlpha',0.4,'EdgeColor','none');
h_sim2 = plot(scotoma_bins, med2, '-', 'Color',sim_line,'LineWidth',2);
yline(0,'--','Color',[0.55 0.55 0.55],'LineWidth',1);
xline(emp_x(wt_idx), ':', 'sim 0% = WT', 'Color',[0.5 0.5 0.5],'LineWidth',1, ...
      'LabelVerticalAlignment','bottom','LabelHorizontalAlignment','left', ...
      'FontSize',7.5,'FontName','Arial');

% Empirical group overlays
h_emp2 = gobjects(1, n_groups);
for g = 1:n_groups
    pt_col = wt_color;
    if ~strcmp(phys_groups(g).name, 'WT')
        pt_col = cDTR_color;
    end
    plot([emp_x(g)-emp_x_half(g), emp_x(g)+emp_x_half(g)], ...
         [emp_delta2(g), emp_delta2(g)], '-', 'Color',pt_col,'LineWidth',1.4);
    plot([emp_x(g), emp_x(g)], emp_delta2_ci(:,g)', '-', 'Color',pt_col,'LineWidth',1.4);
    h_emp2(g) = scatter(emp_x(g), emp_delta2(g), 80, pt_col, marker_shapes{g}, 'filled', ...
        'MarkerEdgeColor','k','LineWidth',0.8);
    text(emp_x(g), emp_delta2_ci(2,g) + y_pad*0.4, grp_labels{g}, ...
         'FontSize',8,'FontWeight','bold','Color',pt_col, ...
         'HorizontalAlignment','center','VerticalAlignment','bottom');
end

% Significance asterisks
for i = 1:numel(test_groups)
    gname = test_groups{i};
    gi = find(strcmp({phys_groups.name}, gname));
    ast = S.sig_stars(p_pct2.(gname));
    if ~isempty(ast)
        text(emp_x(gi), emp_delta2_ci(2,gi) + y_pad*0.9, ast, ...
             'FontSize',11,'Color',cDTR_color,'HorizontalAlignment','center','FontWeight','bold');
    end
end

hold off;
ylim(y_shared);
xlabel('Scotoma coverage / cone loss (%)');
ylabel('\Delta spikes (Inferior_{90} - Superior_{90}), WT-normalized');
title({'90\circ: Inferior - Superior delta spikes', ...
       'simulated + empirical (WT anchored to sim 0%; DTR relative to WT)'}, ...
      'FontWeight','normal','FontSize',10.5);
legend([h_sim2, h_emp2], [{'Simulated (median, 95% CI)'}, grp_labels], ...
       'Location','northeast','Box','off','FontSize',8,'NumColumns',2);
set(ax2,'Box','off','TickDir','out','FontSize',11,'XTick',scotoma_bins);
xtickangle(45); grid on;

exportgraphics(fig2, fullfile(save_dir,'scotoma_delta_spikes_90.png'),'Resolution',150);
fprintf('Figure saved as %s\n', fullfile(save_dir,'scotoma_delta_spikes_90.png'));