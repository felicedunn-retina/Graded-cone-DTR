%% main_signal_reliability.m
% Characterises how the reliability of the retinal asymmetry signal
% degrades as a function of cone loss, using two complementary metrics:
%
%   SNR  = mean(Delta_DTR) / std(Delta_DTR)
%          normalised to the WT SNR so that WT = 1.
%          Captures biological signal quality: how large is the asymmetry
%          signal relative to its across-animal variability?
%
%   CI width = 97.5th - 2.5th percentile of the bootstrap delta distribution
%              (same bootstrap distributions used in main_alpha_gamma.m)
%              Captures estimation uncertainty: how wide is the 95% CI on
%              the group median asymmetry?
%
% Both metrics are computed for the 270 deg convention (Superior - Inferior)
% and plotted against mean cone loss (%) on the x-axis, with WT at 0%.
% Horizontal error bars show +- SEM of measured cone loss per DTR group.
%
% A secondary panel shows the same CI width expressed as a fraction of the
% matched simulated bin range, providing a model-referenced reliability index:
% values > 1 indicate the CI width exceeds the full range of the reference,
% meaning the estimate cannot usefully constrain alpha.
%
% Requires: load_data.m, stats_helpers.m (same folder).

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

data = load_data();
S    = stats_helpers();

N_BOOT = 10000;
rng(42);

%% ── Color definitions ────────────────────────────────────────────────────
wt_color   = [0,   0,   0  ];           % black for WT
cDTR_color = [23,  121, 119] / 256;     % teal for all cone-DTR groups

%% ── Simulated scotoma: bin-wise mean delta spikes (270 convention) ───────
x1_mean = mean(data.scotoma_superior_up,   1) - mean(data.scotoma_inferior_up,   1);

% Matched bin ranges (same as main_alpha_gamma.m)
bin_ranges = struct('DTR_30', 2:5, 'DTR_31_50', 6:7, 'DTR_50', 8:12);

%% ── Empirical groups (270 convention only) ───────────────────────────────
emp_groups = struct( ...
    'name',   {'WT',               'DTR_30',              'DTR_31_50',              'DTR_50'}, ...
    'Sup270', {data.WT_Superior_270, data.DTR_30_Superior_270, data.DTR_31_50_Superior_270, data.DTR_50_Superior_270}, ...
    'Inf270', {data.WT_Inferior_270, data.DTR_30_Inferior_270, data.DTR_31_50_Inferior_270, data.DTR_50_Inferior_270} ...
);
n_groups = numel(emp_groups);

% Cone loss x-axis: WT = 0%, DTR groups = measured mean +- SEM
cone_mean = [0,  23.0359,  38.8566,  62.2219];
cone_sem  = [0,   3.8945,   1.7028,   2.0396];

%% ── Compute raw delta distributions and SNR for each group ───────────────
% Delta = Superior_270 - Inferior_270 across all animals (unpaired)
% SNR = mean(delta_vals) / std(delta_vals), normalised to WT SNR

delta_vals = cell(1, n_groups);
delta_mean = zeros(1, n_groups);
delta_std  = zeros(1, n_groups);
snr_raw    = zeros(1, n_groups);

for g = 1:n_groups
    sup = emp_groups(g).Sup270(:);
    inf = emp_groups(g).Inf270(:);
    % Pool all individual superior and inferior values as a single
    % unpaired delta distribution: one delta per animal per side
    % is not directly available, so we characterise the distributional
    % properties of each sample separately and derive SNR as:
    %   mean(Sup - mean(Inf)) / sqrt(var(Sup) + var(Inf))
    % This is the signal-to-noise of the group-level asymmetry estimate,
    % analogous to a two-sample t-statistic numerator/denominator.
    mu_sup = mean(sup);  mu_inf = mean(inf);
    sd_sup = std(sup);   sd_inf = std(inf);
    n_sup  = numel(sup); n_inf  = numel(inf);

    delta_mean(g) = mu_sup - mu_inf;
    delta_std(g)  = sqrt(sd_sup^2 + sd_inf^2);   % pooled SD of difference
    snr_raw(g)    = delta_mean(g) / delta_std(g);
end

% Normalise to WT SNR (WT -> 1)
wt_idx  = find(strcmp({emp_groups.name}, 'WT'));
snr_norm = snr_raw / snr_raw(wt_idx);

%% ── Theoretical SNR model ────────────────────────────────────────────────
% Derivation (see manuscript methods):
% When cone loss fraction c reduces the superior drive linearly:
%   Delta(c) = mu0 * (1 - c)
% and noise has a Poisson-like signal-dependent component plus a floor:
%   sigma_Delta(c) = sqrt(2*sigma0^2 + phi*mu0*(1-c))
% the SNR is:
%   SNR(c) = mu0*(1-c) / sqrt(2*sigma0^2 + phi*mu0*(1-c))
%
% Normalised to WT (c=0):
%   SNR_norm(c) = SNR(c) / SNR(0)
%   SNR(0)      = mu0 / sqrt(2*sigma0^2 + phi*mu0)
%
% Two free parameters after fixing mu0 = WT mean(Sup270):
%   sigma0 : signal-independent noise floor (spikes)
%   phi    : Fano factor (variance/mean of spike counts)
%
% We fit SNR_norm(c) to the four empirical group means using nonlinear
% least squares (lsqcurvefit).

mu0 = mean(emp_groups(wt_idx).Sup270);   % WT superior mean spike rate

% SNR as a function of fractional cone loss (0-1), given parameters [sigma0, phi]
snr_theory_raw = @(p, c) (mu0 .* (1-c)) ./ sqrt(2*p(1)^2 + p(2)*mu0.*(1-c));

% Normalise to WT: divide by SNR at c=0
snr_theory_norm = @(p, c) snr_theory_raw(p, c) ./ snr_theory_raw(p, 0);

% Fit to empirical normalised SNR at the four group cone loss fractions
c_frac = cone_mean / 100;   % convert % to fraction

opts_fit = optimoptions('lsqcurvefit','Display','off');
p0   = [5,   0.5];     % initial guess: sigma0=5 spikes, phi=0.5
lb   = [0,   0  ];     % lower bounds
ub   = [Inf, 10 ];     % upper bounds

p_snr_fit = lsqcurvefit(@(p,c) snr_theory_norm(p,c), p0, c_frac, snr_norm, lb, ub, opts_fit);
sigma0_fit = p_snr_fit(1);
phi_fit    = p_snr_fit(2);

snr_pred   = snr_theory_norm(p_snr_fit, c_frac);
ss_res     = sum((snr_norm - snr_pred).^2);
ss_tot     = sum((snr_norm - mean(snr_norm)).^2);
r2_snr_fit = 1 - ss_res/ss_tot;

% Theoretical curve over 0-100% cone loss for plotting
c_curve = linspace(0, 1, 300);
snr_curve = snr_theory_norm(p_snr_fit, c_curve);

fprintf('── Theoretical SNR model fit ─────────────────────────────────────────\n');
fprintf('  SNR(c) = mu0*(1-c) / sqrt(2*sigma0^2 + phi*mu0*(1-c)),  normalised to WT\n');
fprintf('  mu0 (WT superior mean)  : %.3f spikes\n', mu0);
fprintf('  sigma0 (noise floor)    : %.3f spikes\n', sigma0_fit);
fprintf('  phi (Fano factor)       : %.3f\n', phi_fit);
fprintf('  R^2 of fit to 4 groups  : %.3f\n\n', r2_snr_fit);

% Predicted cone loss at which SNR drops below given thresholds
thresholds = [0.75, 0.5, 0.25];
fprintf('  Predicted cone loss at SNR thresholds:\n');
for thr = thresholds
    % Find crossing by solving snr_theory_norm(p, c) = thr numerically
    try
        c_cross = fzero(@(c) snr_theory_norm(p_snr_fit, c) - thr, [0, 0.9999]);
        fprintf('    SNR = %.2f: cone loss = %.1f%%\n', thr, c_cross*100);
    catch
        fprintf('    SNR = %.2f: no crossing found in 0-100%%\n', thr);
    end
end
fprintf('\n');

%% ── Bootstrap CI width for each group ────────────────────────────────────
% Uses the same unpaired bootstrap of medians as main_alpha_gamma.m.
% CI width = 97.5th - 2.5th percentile of the bootstrap distribution.
% Also compute CI width as a fraction of the matched simulated bin range.

ci_lo   = zeros(1, n_groups);
ci_hi   = zeros(1, n_groups);
ci_width = zeros(1, n_groups);
ci_width_norm = zeros(1, n_groups);   % normalised to simulated range

test_names = {'DTR_30','DTR_31_50','DTR_50'};

for g = 1:n_groups
    grp = emp_groups(g);
    r = S.bootstrap_delta_medians(grp.Sup270, grp.Inf270, N_BOOT, 'A_minus_B');
    ci_lo(g)   = r.ci(1);
    ci_hi(g)   = r.ci(2);
    ci_width(g) = r.ci(2) - r.ci(1);

    % Normalise CI width to matched simulated bin range
    if strcmp(emp_groups(g).name, 'WT')
        % WT matched to 0% scotoma bin (single point) — use full x1_mean range
        ci_width_norm(g) = ci_width(g) / range(x1_mean);
    else
        bins = bin_ranges.(emp_groups(g).name);
        sim_range = max(x1_mean(bins)) - min(x1_mean(bins));
        if sim_range == 0
            % Single bin (DTR_31_50 matched to bins 6:7 may have small range)
            sim_range = abs(mean(x1_mean(bins)));
        end
        ci_width_norm(g) = ci_width(g) / sim_range;
    end
end

%% ── Print summary ─────────────────────────────────────────────────────────
fprintf('── Signal reliability as a function of cone loss (270 deg) ──────────\n');
fprintf('%-12s  %10s  %10s  %10s  %12s  %12s  %14s\n', ...
        'Group','cone_loss','delta_mean','delta_std','SNR (norm)','CI width','CI/sim range');
for g = 1:n_groups
    fprintf('%-12s  %10.2f  %10.3f  %10.3f  %12.3f  %12.3f  %14.3f\n', ...
        emp_groups(g).name, cone_mean(g), delta_mean(g), delta_std(g), ...
        snr_norm(g), ci_width(g), ci_width_norm(g));
end
fprintf('\nNote: CI/sim range > 1 means the bootstrap CI exceeds the full\n');
fprintf('range of the simulated delta at matched bins — alpha is unconstrained.\n\n');

%% ── Figures ───────────────────────────────────────────────────────────────
marker_shapes = {'o','s','^','d'};
x_fit = linspace(-2, 102, 300);

% ── Figure 1: Normalised SNR ──────────────────────────────────────────────
fig1 = figure('Name','SNR vs cone loss','NumberTitle','off', ...
       'Color','w','Position',[80 80 560 480]);
set(fig1,'defaultAxesFontName','Arial','defaultTextFontName','Arial', ...
         'defaultLegendFontName','Arial');
ax1 = axes(fig1);
hold on;

% Reference line: WT SNR = 1
yline(1,'--','Color',[0.5 0.5 0.5],'LineWidth',1,'DisplayName','WT = 1');

% Linear trend (secondary reference, lighter)
p_snr = polyfit(cone_mean, snr_norm, 1);
plot(x_fit, polyval(p_snr, x_fit), '--', 'Color', [0.6 0.6 0.6], ...
     'LineWidth', 1.2, 'DisplayName', 'Linear trend');

% Theoretical SNR curve
plot(c_curve*100, snr_curve, '-', 'Color', [0 0 0], 'LineWidth', 2.5, ...
     'DisplayName', sprintf('Theory (\\sigma_0=%.1f, \\phi=%.2f, R^2=%.2f)', ...
     sigma0_fit, phi_fit, r2_snr_fit));

for g = 1:n_groups
    pt_col = wt_color;
    if ~strcmp(emp_groups(g).name, 'WT'); pt_col = cDTR_color; end
    if cone_sem(g) > 0
        plot([cone_mean(g)-cone_sem(g), cone_mean(g)+cone_sem(g)], ...
             [snr_norm(g), snr_norm(g)], '-', 'Color', pt_col, ...
             'LineWidth', 1.2, 'HandleVisibility','off');
    end
    scatter(cone_mean(g), snr_norm(g), 80, pt_col, marker_shapes{g}, 'filled', ...
            'MarkerEdgeColor','k','LineWidth',0.8, ...
            'DisplayName', strrep(emp_groups(g).name,'_','\_'));
    text(cone_mean(g)+1.5, snr_norm(g), strrep(emp_groups(g).name,'_','\_'), ...
         'FontSize',8,'Color',pt_col,'VerticalAlignment','middle');
end

hold off;
xlabel('Mean cone loss (%)','FontSize',11);
ylabel('Normalised SNR  (WT = 1)','FontSize',11);
title({'Retinal asymmetry SNR vs. cone loss', ...
       '270\circ convention | theoretical model overlay'}, ...
      'FontWeight','normal','FontSize',11);
xlim([0 100]);
ylim([0, max(snr_norm) * 1.35]);
set(ax1,'Box','off','TickDir','out','FontSize',11,'XTick',0:20:100);
legend('Location','northeast','Box','off','FontSize',8);
grid on;

save_dir = fullfile(pwd, 'figures');
if ~isfolder(save_dir); mkdir(save_dir); end
exportgraphics(fig1, fullfile(save_dir,'snr_vs_cone_loss.png'), 'Resolution',150);
fprintf('Figure saved as %s\n', fullfile(save_dir,'snr_vs_cone_loss.png'));

% ── Figure 2: CI width (absolute and normalised) ──────────────────────────
fig2 = figure('Name','CI width vs cone loss','NumberTitle','off', ...
       'Color','w','Position',[660 80 900 480]);
set(fig2,'defaultAxesFontName','Arial','defaultTextFontName','Arial', ...
         'defaultLegendFontName','Arial');

% ── Panel 1: Absolute CI width ────────────────────────────────────────────
ax2 = subplot(1,2,1);
hold on;

yline(0,'--','Color',[0.5 0.5 0.5],'LineWidth',0.8,'HandleVisibility','off');
p_ci = polyfit(cone_mean, ci_width, 1);
plot(x_fit, polyval(p_ci, x_fit), '-', 'Color', color_lighten(cDTR_color), ...
     'LineWidth', 1.5, 'HandleVisibility','off');

for g = 1:n_groups
    pt_col = wt_color;
    if ~strcmp(emp_groups(g).name, 'WT'); pt_col = cDTR_color; end
    if cone_sem(g) > 0
        plot([cone_mean(g)-cone_sem(g), cone_mean(g)+cone_sem(g)], ...
             [ci_width(g), ci_width(g)], '-', 'Color', pt_col, ...
             'LineWidth', 1.2, 'HandleVisibility','off');
    end
    scatter(cone_mean(g), ci_width(g), 80, pt_col, marker_shapes{g}, 'filled', ...
            'MarkerEdgeColor','k','LineWidth',0.8, ...
            'DisplayName', strrep(emp_groups(g).name,'_','\_'));
    text(cone_mean(g)+1.5, ci_width(g), strrep(emp_groups(g).name,'_','\_'), ...
         'FontSize',8,'Color',pt_col,'VerticalAlignment','middle');
end

hold off;
xlabel('Mean cone loss (%)','FontSize',11);
ylabel('Bootstrap 95% CI width  (spikes)','FontSize',11);
title({'Bootstrap CI width on \Delta spikes', 'vs. cone loss'}, ...
      'FontWeight','normal','FontSize',11);
xlim([0 100]);
set(ax2,'Box','off','TickDir','out','FontSize',11,'XTick',0:20:100);
legend('Location','northwest','Box','off','FontSize',9);
grid on;

% ── Panel 2: CI width normalised to simulated bin range ───────────────────
ax3 = subplot(1,2,2);
hold on;

yline(1,'--','Color',[0.85 0.45 0.0],'LineWidth',1.5, ...
      'DisplayName','CI = simulated range');
p_cn = polyfit(cone_mean, ci_width_norm, 1);
plot(x_fit, polyval(p_cn, x_fit), '-', 'Color', color_lighten(cDTR_color), ...
     'LineWidth', 1.5, 'HandleVisibility','off');

for g = 1:n_groups
    pt_col = wt_color;
    if ~strcmp(emp_groups(g).name, 'WT'); pt_col = cDTR_color; end
    if cone_sem(g) > 0
        plot([cone_mean(g)-cone_sem(g), cone_mean(g)+cone_sem(g)], ...
             [ci_width_norm(g), ci_width_norm(g)], '-', 'Color', pt_col, ...
             'LineWidth', 1.2, 'HandleVisibility','off');
    end
    scatter(cone_mean(g), ci_width_norm(g), 80, pt_col, marker_shapes{g}, 'filled', ...
            'MarkerEdgeColor','k','LineWidth',0.8, ...
            'DisplayName', strrep(emp_groups(g).name,'_','\_'));
    text(cone_mean(g)+1.5, ci_width_norm(g), strrep(emp_groups(g).name,'_','\_'), ...
         'FontSize',8,'Color',pt_col,'VerticalAlignment','middle');
end

hold off;
xlabel('Mean cone loss (%)','FontSize',11);
ylabel('CI width / simulated bin range','FontSize',11);
title({'Relative CI width', '(> 1: \alpha unconstrained)'}, ...
      'FontWeight','normal','FontSize',11);
xlim([0 100]);
set(ax3,'Box','off','TickDir','out','FontSize',11,'XTick',0:20:100);
legend('Location','northwest','Box','off','FontSize',9);
grid on;

sgtitle({'Bootstrap CI width as a function of cone loss  |  270\circ convention', ...
         'Horizontal bars: \pm SEM of measured cone loss'}, ...
        'FontSize',11,'FontWeight','bold');

exportgraphics(fig2, fullfile(save_dir,'ci_width_vs_cone_loss.png'), 'Resolution',150);
fprintf('Figure saved as %s\n', fullfile(save_dir,'ci_width_vs_cone_loss.png'));

%% ── Local helper ─────────────────────────────────────────────────────────
function out = color_lighten(rgb)
out = min(rgb + (1 - rgb) * 0.45, 1);
end