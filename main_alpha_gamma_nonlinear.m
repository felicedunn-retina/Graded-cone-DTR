%% main_alpha_gamma_nonlinear.m
% As main_alpha_gamma.m but replaces the linear post-retinal transfer
% function (beta) with a nonlinear exponential saturation model:
%
%   f(Delta) = a * (1 - exp(-b * Delta)) + c
%
% This model was selected over linear, power-law, sigmoid, Hill, and
% quadratic alternatives on the basis of lowest AIC (AIC = -37.08,
% R2 = 0.825 vs R2 = 0.582 for linear) and biological plausibility:
% OKR gain saturates as retinal asymmetry increases and approaches a
% floor as the signal disappears, consistent with the bounded nature of
% the optokinetic response.
%
% gamma is redefined as:
%   gamma = OKR_DTR / f(Delta_DTR)
% where f(.) is the fitted exponential saturation curve evaluated at the
% empirical DTR delta. This retains the post-retinal interpretation of
% gamma: it compares the DTR OKR to what the unadapted post-retinal
% circuit would produce given the retinal signal it received.
% The interpretation is identical to the linear case — only the reference
% function changes.
%
% Because the exponential saturation model saturates naturally beyond the
% data range, extrapolation for DTR_30 and DTR_31_50 (whose normalized
% deltas exceed the simulated range) is better constrained than with a
% linear model.
%
% Analysis restricted to 270 deg (Superior - Inferior).
% Requires: load_data.m, stats_helpers.m (same folder).

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

data = load_data();
S    = stats_helpers();
c    = data.color;

N_BOOT = 10000;
rng(42);

%% ── Simulated scotoma: bin-wise mean delta spikes ────────────────────────
x1_mean = mean(data.scotoma_superior_up,   1) - mean(data.scotoma_inferior_up,   1);
x2_mean = mean(data.scotoma_inferior_down, 1) - mean(data.scotoma_superior_down, 1);

%% ── Simulated scotoma: nonlinear OKR fit (beta = exp saturation model) ───
% f(Delta) = a * (1 - exp(-b * Delta)) + c
% Fitted to the 12 simulated bin means of (Delta_spikes, normalized_OKR).
% Parameters estimated using nonlinear least squares (lsqcurvefit).
% Model selection: lowest AIC among linear, power-law, exponential
% saturation, sigmoid, Hill, and quadratic models (AIC = -37.08, R2=0.825).

y1_mean_raw = mean(data.scotoma_OKR_superior, 1);
y2_mean_raw = mean(data.scotoma_OKR_inferior, 1);

[y1_mean, ~] = S.normalize_to_endpoints(y1_mean_raw, ...
    std(data.scotoma_OKR_superior,0,1)/sqrt(size(data.scotoma_OKR_superior,1)));
[y2_mean, ~] = S.normalize_to_endpoints(y2_mean_raw, ...
    std(data.scotoma_OKR_inferior,0,1)/sqrt(size(data.scotoma_OKR_inferior,1)));

% Exponential saturation: f(x, p) = p(1)*(1-exp(-p(2)*x)) + p(3)
exp_sat = @(p, x) p(1) .* (1 - exp(-p(2) .* x)) + p(3);

% Fit for 270 deg
opts = optimoptions('lsqcurvefit', 'Display', 'off');
lb1 = [0,    0,   -1];   % lower bounds: a>=0, b>=0, c>=-1
ub1 = [2,    5,    1];   % upper bounds
p0  = [1.2,  0.17, -0.2];
p1_fit = lsqcurvefit(@(p,x) exp_sat(p,x), p0, x1_mean(:)', y1_mean(:)', lb1, ub1, opts);

y1_pred = exp_sat(p1_fit, x1_mean);
ss_res1 = sum((y1_mean - y1_pred).^2);
ss_tot1 = sum((y1_mean - mean(y1_mean)).^2);
r2_nl1  = 1 - ss_res1 / ss_tot1;

% AIC for nonlinear fit (3 parameters)
n_bins = numel(x1_mean);
aic_nl1  = n_bins * log(ss_res1/n_bins) + 2*3;

% Compare against linear for reference
p1_lin   = polyfit(x1_mean(:), y1_mean(:), 1);
ss_lin1  = sum((y1_mean - polyval(p1_lin, x1_mean)).^2);
r2_lin1  = 1 - ss_lin1/ss_tot1;
aic_lin1 = n_bins * log(ss_lin1/n_bins) + 2*2;

fprintf('── Post-retinal transfer function: model comparison (270 deg) ───────\n');
fprintf('  Linear:    R2=%.3f  AIC=%.2f\n', r2_lin1, aic_lin1);
fprintf('  Exp sat:   R2=%.3f  AIC=%.2f  >> selected\n', r2_nl1, aic_nl1);
fprintf('  Exp sat params: a=%.4f  b=%.4f  c=%.4f\n', p1_fit(1), p1_fit(2), p1_fit(3));
fprintf('  f(Delta) = %.4f * (1 - exp(-%.4f * Delta)) + (%.4f)\n\n', ...
        p1_fit(1), p1_fit(2), p1_fit(3));

%% ── Empirical groups ─────────────────────────────────────────────────────
emp_groups = struct( ...
    'name',   {'WT',           'DTR_30',           'DTR_31_50',           'DTR_50'}, ...
    'Sup270', {data.WT_Superior_270, data.DTR_30_Superior_270, data.DTR_31_50_Superior_270, data.DTR_50_Superior_270}, ...
    'Inf270', {data.WT_Inferior_270, data.DTR_30_Inferior_270, data.DTR_31_50_Inferior_270, data.DTR_50_Inferior_270}, ...
    'Sup90',  {data.WT_Superior_90,  data.DTR_30_Superior_90,  data.DTR_31_50_Superior_90,  data.DTR_50_Superior_90}, ...
    'Inf90',  {data.WT_Inferior_90,  data.DTR_30_Inferior_90,  data.DTR_31_50_Inferior_90,  data.DTR_50_Inferior_90}, ...
    'OKR_sup',{data.WT_OKR_superior, data.DTR_OKR_30_superior, data.DTR_OKR_31_50_superior, data.DTR_OKR_50_superior}, ...
    'OKR_inf',{data.WT_OKR_inferior, data.DTR_OKR_30_inferior, data.DTR_OKR_31_50_inferior, data.DTR_OKR_50_inferior} ...
);
n_groups = numel(emp_groups);
wt_idx   = find(strcmp({emp_groups.name}, 'WT'));

% OKR normalization reference
wt_sup_mean = mean(data.WT_OKR_superior);
wt_inf_mean = mean(data.WT_OKR_inferior);

% DTR-to-bin matching (same as main_delta_spikes_vs_okr_with_DTR.m)
% scotoma_bins indices: 1=0%, 2=5%, 3=15%, 4=25%, 5=35%, 6=45%,
%                       7=55%, 8=65%, 9=75%, 10=85%, 11=95%, 12=100%
bin_ranges = struct('DTR_30', 2:5, 'DTR_31_50', 6:7, 'DTR_50', 8:12);
test_names = {'DTR_30','DTR_31_50','DTR_50'};

%% ── Bootstrap physiology deltas for all groups ───────────────────────────
% Store raw (un-normalized) bootstrap distributions; we apply k afterward.
raw_x1_boot = cell(1, n_groups);
raw_x2_boot = cell(1, n_groups);
raw_x1_med  = zeros(1, n_groups);
raw_x2_med  = zeros(1, n_groups);

for g = 1:n_groups
    grp = emp_groups(g);
    r270 = S.bootstrap_delta_medians(grp.Sup270, grp.Inf270, N_BOOT, 'A_minus_B');
    r90  = S.bootstrap_delta_medians(grp.Sup90,  grp.Inf90,  N_BOOT, 'B_minus_A');
    raw_x1_boot{g} = r270.boot_delta;
    raw_x2_boot{g} = r90.boot_delta;
    raw_x1_med(g)  = r270.boot_delta_median;
    raw_x2_med(g)  = r90.boot_delta_median;
end

% Normalization scale factors: anchor WT delta to simulated 0% bin
k1 = x1_mean(1) / raw_x1_med(wt_idx);
k2 = x2_mean(1) / raw_x2_med(wt_idx);

% Apply normalization to all bootstrap distributions and medians
for g = 1:n_groups
    raw_x1_boot{g} = raw_x1_boot{g} * k1;
    raw_x2_boot{g} = raw_x2_boot{g} * k2;
end
norm_x1_med = raw_x1_med * k1;
norm_x2_med = raw_x2_med * k2;

%% ── Compute alpha and gamma with bootstrap CIs ───────────────────────────
% For each DTR group:
%   alpha = Delta_DTR_norm / mean(Delta_sim at matched bins)
%         bootstrap: each iteration of emp_x_boot{g} / sim_ref_mean
%
%   gamma = OKR_DTR_norm / (beta * Delta_DTR_norm)
%         bootstrap: resample OKR values independently on each iteration,
%         divide by (beta * corresponding bootstrap delta)
%         -> samples OKR and physiology variation separately

results = struct();

fprintf('── Alpha (retinal factor) and Gamma (post-retinal factor) ───────────\n');
fprintf('   alpha = 1: faithful propagation | >1: retinal compensation | <1: retinal exacerbation\n');
fprintf('   gamma = 1: on simulated line    | >1: post-ret compensation | <1: post-ret exacerbation\n\n');
fprintf('%-12s  %8s  %8s  %20s  %8s  %8s  %20s  %12s\n', ...
        'Group','Conv','alpha','alpha 95% CI','gamma','gamma 95% CI','Interpretation');

for i = 1:numel(test_names)
    gname = test_names{i};
    gi    = find(strcmp({emp_groups.name}, gname));
    bins  = bin_ranges.(gname);
    grp   = emp_groups(gi);

    % Simulated reference delta at matched bins (point estimate)
    sim_ref1 = mean(x1_mean(bins));
    sim_ref2 = mean(x2_mean(bins));

    % Empirical OKR (normalized to WT)
    okr_sup_vals = grp.OKR_sup / wt_sup_mean;  % [n_animals x 1]
    okr_inf_vals = grp.OKR_inf / wt_inf_mean;
    n_okr_sup    = numel(okr_sup_vals);
    n_okr_inf    = numel(okr_inf_vals);

    % ── Alpha bootstrap ───────────────────────────────────────────────────
    % alpha_boot(b) = emp_x_boot{gi}(b) / sim_ref
    % (sim_ref is a fixed mean, not resampled — it's the model reference)
    alpha1_boot = raw_x1_boot{gi} / sim_ref1;
    alpha2_boot = raw_x2_boot{gi} / sim_ref2;

    alpha1_med = median(alpha1_boot);
    alpha2_med = median(alpha2_boot);
    alpha1_ci  = prctile(alpha1_boot, [2.5 97.5]);
    alpha2_ci  = prctile(alpha2_boot, [2.5 97.5]);

    % p-value: does CI exclude 1?
    p_alpha1 = 2 * min(mean(alpha1_boot >= 1), mean(alpha1_boot <= 1));
    p_alpha2 = 2 * min(mean(alpha2_boot >= 1), mean(alpha2_boot <= 1));

    % ── Gamma bootstrap ───────────────────────────────────────────────────
    % gamma = OKR_DTR / (beta * Delta_DTR)
    % ── Gamma bootstrap (270, nonlinear exp_sat) ──────────────────────────
    % gamma = OKR_DTR / f(Delta_DTR)
    % f(.) is the exponential saturation model evaluated at each bootstrap
    % sample of Delta_DTR. OKR animals are resampled independently.
    % NaN iterations (near-zero denominator) are removed before summarising.
    gamma1_boot = nan(N_BOOT, 1);
    gamma2_boot = nan(N_BOOT, 1);  % placeholder — 90 deg not modeled

    for b = 1:N_BOOT
        okr1_b   = mean(okr_sup_vals(randi(n_okr_sup, n_okr_sup, 1)));
        delta1_b = raw_x1_boot{gi}(b);
        f_pred   = exp_sat(p1_fit, delta1_b);
        if abs(f_pred) > 1e-6
            gamma1_boot(b) = okr1_b / f_pred;
        end
    end
    gamma1_boot_clean = gamma1_boot(~isnan(gamma1_boot));

    gamma1_med = median(gamma1_boot_clean);
    gamma2_med = NaN;
    gamma1_ci  = prctile(gamma1_boot_clean, [2.5 97.5]);
    gamma2_ci  = [NaN NaN];

    p_gamma1 = 2 * min(mean(gamma1_boot_clean >= 1), mean(gamma1_boot_clean <= 1));
    p_gamma2 = NaN;

    % ── Interpretation ────────────────────────────────────────────────────
    interp_alpha1 = interp_factor(alpha1_med, alpha1_ci);
    interp_alpha2 = interp_factor(alpha2_med, alpha2_ci);
    interp_gamma1 = interp_factor(gamma1_med, gamma1_ci);
    interp_gamma2 = interp_factor(gamma2_med, gamma2_ci);

    % ── Store ─────────────────────────────────────────────────────────────
    results.(gname).alpha1 = struct('median',alpha1_med,'ci',alpha1_ci, ...
        'boot',alpha1_boot,'p',p_alpha1,'interp',interp_alpha1);
    results.(gname).alpha2 = struct('median',alpha2_med,'ci',alpha2_ci, ...
        'boot',alpha2_boot,'p',p_alpha2,'interp',interp_alpha2);
    results.(gname).gamma1 = struct('median',gamma1_med,'ci',gamma1_ci, ...
        'boot',gamma1_boot,'p',p_gamma1,'interp',interp_gamma1);
    results.(gname).gamma2 = struct('median',gamma2_med,'ci',gamma2_ci, ...
        'boot',gamma2_boot,'p',p_gamma2,'interp',interp_gamma2);

    % ── Print ─────────────────────────────────────────────────────────────
    fprintf('%-12s  %8s  %8.3f  [%5.3f, %5.3f]  %8.3f  [%5.3f, %5.3f]  retinal: %s\n', ...
        gname, '270', alpha1_med, alpha1_ci(1), alpha1_ci(2), ...
               gamma1_med, gamma1_ci(1), gamma1_ci(2), interp_alpha1);
    fprintf('%-12s  %8s  %8s  %18s  %8s  %18s  post-ret: %s\n', ...
        '', '', '', '', '', '', interp_gamma1);
    fprintf('%-12s  %8s  %8.3f  [%5.3f, %5.3f]  %8.3f  [%5.3f, %5.3f]  retinal: %s\n', ...
        gname, '90', alpha2_med, alpha2_ci(1), alpha2_ci(2), ...
               gamma2_med, gamma2_ci(1), gamma2_ci(2), interp_alpha2);
    fprintf('%-12s  %8s  %8s  %18s  %8s  %18s  post-ret: %s\n\n', ...
        '', '', '', '', '', '', interp_gamma2);
end

fprintf('p-values (two-tailed, H0: factor = 1):\n');
fprintf('%-12s  %6s  %10s  %10s  %10s  %10s\n', 'Group','Conv','p_alpha','p_gamma','Sig_alpha','Sig_gamma');
for i = 1:numel(test_names)
    gname = test_names{i};
    for conv = {'270','90'}
        if strcmp(conv{1},'270')
            pa = results.(gname).alpha1.p;
            pg = results.(gname).gamma1.p;
        else
            pa = results.(gname).alpha2.p;
            pg = results.(gname).gamma2.p;
        end
        fprintf('%-12s  %6s  %10.4f  %10.4f  %10s  %10s\n', ...
            gname, conv{1}, pa, pg, S.sig_stars(pa), S.sig_stars(pg));
    end
end
fprintf('\nSignificance: * p<0.05  ** p<0.01  *** p<0.001\n\n');

%% ── Three-term decomposition (270 only, nonlinear f) ────────────────────
% OKR_DTR / OKR_WT = input_loss  x  alpha  x  gamma
% input_loss = f(Delta_sim(s*)) / f(Delta_sim(0%))
%            = nonlinear predicted OKR at matched bins / predicted at 0%
% This replaces the linear ratio Delta_sim(s*)/Delta_sim(0%) with the
% nonlinear model prediction, which is more accurate and naturally bounded.

sim_0pct_1 = x1_mean(1);
f_at_0pct  = exp_sat(p1_fit, sim_0pct_1);   % = predicted OKR at WT anchor

fprintf('── Three-term decomposition (270 deg, nonlinear f) ──────────────────\n');
fprintf('   OKR_DTR/OKR_WT = input_loss x alpha x gamma\n');
fprintf('   input_loss = f(Delta_sim(s*)) / f(Delta_sim(0%%))\n\n');
fprintf('%-12s  %10s  %10s  %10s  %10s  %12s\n', ...
        'Group','input_loss','alpha','gamma','Product','Actual OKR/WT');

for i = 1:numel(test_names)
    gname = test_names{i};
    gi    = find(strcmp({emp_groups.name}, gname));
    bins  = bin_ranges.(gname);

    sim_ref1    = mean(x1_mean(bins));
    f_at_ref    = exp_sat(p1_fit, sim_ref1);
    input_loss1 = f_at_ref / f_at_0pct;
    alpha1_med  = results.(gname).alpha1.median;
    gamma1_med  = results.(gname).gamma1.median;
    product1    = input_loss1 * alpha1_med * gamma1_med;
    actual1     = mean(emp_groups(gi).OKR_sup) / wt_sup_mean;

    fprintf('%-12s  %10.3f  %10.3f  %10.3f  %10.3f  %12.3f\n', ...
        gname, input_loss1, alpha1_med, gamma1_med, product1, actual1);

    results.(gname).decomp1 = struct('input_loss',input_loss1,'product',product1,'actual',actual1);
end
fprintf('\n');

%% ── Figure 1: Nonlinear fit vs. data ─────────────────────────────────────
x_curve = linspace(min(x1_mean)-1, max(x1_mean)+2, 300);
y_curve = exp_sat(p1_fit, x_curve);

% Also compute linear fit for visual comparison
p1_lin  = polyfit(x1_mean(:), y1_mean(:), 1);
y_lin_curve = polyval(p1_lin, x_curve);

fig0 = figure('Name','Nonlinear OKR fit','NumberTitle','off', ...
       'Color','w','Position',[80 80 560 460]);
set(fig0,'defaultAxesFontName','Arial','defaultTextFontName','Arial');
hold on;
plot(x_curve, y_lin_curve, '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.5, ...
     'DisplayName', sprintf('Linear (R^2=%.3f)', r2_lin1));
plot(x_curve, y_curve, '-', 'Color', c.Sup_2, 'LineWidth', 2, ...
     'DisplayName', sprintf('Exp saturation (R^2=%.3f)', r2_nl1));
scatter(x1_mean, y1_mean, 55, c.Sup_1, 'filled', ...
        'MarkerEdgeColor','k','LineWidth',0.8,'DisplayName','Simulated bins');
xline(0,'--','Color',[0.7 0.7 0.7],'LineWidth',0.8,'HandleVisibility','off');
yline(0,'--','Color',[0.7 0.7 0.7],'LineWidth',0.8,'HandleVisibility','off');
hold off;
xlabel('\Delta spikes (Superior_{270} - Inferior_{270})','FontSize',11);
ylabel('Normalized OKR gain (0% = 1, 100% = 0)','FontSize',11);
title({'Post-retinal transfer function f(\Delta)', ...
       'Exponential saturation vs. linear fit'}, ...
      'FontWeight','normal','FontSize',11);
legend('Location','southeast','Box','off','FontSize',9);
set(gca,'Box','off','TickDir','out','FontSize',11);
grid on;

save_dir = fullfile(pwd, 'figures');
if ~isfolder(save_dir); mkdir(save_dir); end
exportgraphics(fig0, fullfile(save_dir,'nonlinear_okr_fit.png'), 'Resolution',150);
fprintf('Figure saved as %s\n', fullfile(save_dir,'nonlinear_okr_fit.png'));

%% ── Figure 2: Alpha and gamma with 95% CI bars ───────────────────────────
% Two rows (270, 90), two columns (alpha, gamma)
% Each panel shows the three DTR groups as grouped bars with CI error bars.

dtr_names  = test_names;
n_dtr      = numel(dtr_names);
x_pos      = 1:n_dtr;
bar_labels = strrep(dtr_names,'_','\_');

alpha1_meds = arrayfun(@(i) results.(dtr_names{i}).alpha1.median, 1:n_dtr);
alpha2_meds = arrayfun(@(i) results.(dtr_names{i}).alpha2.median, 1:n_dtr);
gamma1_meds = arrayfun(@(i) results.(dtr_names{i}).gamma1.median, 1:n_dtr);
gamma2_meds = arrayfun(@(i) results.(dtr_names{i}).gamma2.median, 1:n_dtr);

alpha1_lo = arrayfun(@(i) results.(dtr_names{i}).alpha1.median - results.(dtr_names{i}).alpha1.ci(1), 1:n_dtr);
alpha1_hi = arrayfun(@(i) results.(dtr_names{i}).alpha1.ci(2)  - results.(dtr_names{i}).alpha1.median, 1:n_dtr);
alpha2_lo = arrayfun(@(i) results.(dtr_names{i}).alpha2.median - results.(dtr_names{i}).alpha2.ci(1), 1:n_dtr);
alpha2_hi = arrayfun(@(i) results.(dtr_names{i}).alpha2.ci(2)  - results.(dtr_names{i}).alpha2.median, 1:n_dtr);
gamma1_lo = arrayfun(@(i) results.(dtr_names{i}).gamma1.median - results.(dtr_names{i}).gamma1.ci(1), 1:n_dtr);
gamma1_hi = arrayfun(@(i) results.(dtr_names{i}).gamma1.ci(2)  - results.(dtr_names{i}).gamma1.median, 1:n_dtr);
gamma2_lo = arrayfun(@(i) results.(dtr_names{i}).gamma2.median - results.(dtr_names{i}).gamma2.ci(1), 1:n_dtr);
gamma2_hi = arrayfun(@(i) results.(dtr_names{i}).gamma2.ci(2)  - results.(dtr_names{i}).gamma2.median, 1:n_dtr);

fig = figure('Name','Alpha and Gamma factors','NumberTitle','off', ...
       'Color','w','Position',[80 80 1000 700]);
set(fig,'defaultAxesFontName','Arial','defaultTextFontName','Arial', ...
        'defaultLegendFontName','Arial');

panels = { ...
    alpha1_meds, alpha1_lo, alpha1_hi, c.Sup_1, c.Sup_2, ...
        '\alpha (retinal factor)', '270\circ  (Superior - Inferior)', 'alpha1'; ...
    gamma1_meds, gamma1_lo, gamma1_hi, c.Sup_1, c.Sup_2, ...
        '\gamma (post-retinal factor)', '270\circ  (Superior - Inferior)', 'gamma1'; ...
    alpha2_meds, alpha2_lo, alpha2_hi, c.Inf_1, c.Inf_2, ...
        '\alpha (retinal factor)', '90\circ  (Inferior - Superior)', 'alpha2'; ...
    gamma2_meds, gamma2_lo, gamma2_hi, c.Inf_1, c.Inf_2, ...
        '\gamma (post-retinal factor)', '90\circ  (Inferior - Superior)', 'gamma2'; ...
};

ax_all = gobjects(1,4);
for p = 1:4
    med   = panels{p,1};
    lo    = panels{p,2};
    hi    = panels{p,3};
    col1  = panels{p,4};
    col2  = panels{p,5};
    ylab  = panels{p,6};
    ttl   = panels{p,7};
    pname = panels{p,8};

    row = ceil(p/2);  col_idx = mod(p-1,2)+1;
    ax = subplot(2, 2, (row-1)*2 + col_idx);
    ax_all(p) = ax;
    hold on;

    % Reference line at 1
    yline(1, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);

    % Bars
    b = bar(x_pos, med, 0.5, 'FaceColor', col1, 'EdgeColor', col2, 'LineWidth', 1.2);

    % 95% CI error bars
    errorbar(x_pos, med, lo, hi, 'k.', 'LineWidth', 1.4, 'CapSize', 8);

    % Significance markers above CI
    p_vals = arrayfun(@(i) results.(dtr_names{i}).(pname).p, 1:n_dtr);
    for j = 1:n_dtr
        ast = S.sig_stars(p_vals(j));
        if ~isempty(ast)
            text(x_pos(j), med(j) + hi(j) + 0.05, ast, ...
                 'FontSize', 11, 'FontWeight', 'bold', 'Color', col2, ...
                 'HorizontalAlignment', 'center');
        end
    end

    hold off;
    set(ax, 'XTick', x_pos, 'XTickLabel', bar_labels, 'Box', 'off', ...
        'TickDir', 'out', 'FontSize', 11);
    ylabel(ylab, 'FontSize', 11);
    title(ttl, 'FontWeight', 'normal', 'FontSize', 11);
    grid on;
end

% Match y-axis limits within each factor type (alpha panels, gamma panels)
ylims_alpha = [ax_all(1).YLim; ax_all(3).YLim];
ylims_gamma = [ax_all(2).YLim; ax_all(4).YLim];
shared_alpha = [min(ylims_alpha(:,1)), max(ylims_alpha(:,2))];
shared_gamma = [min(ylims_gamma(:,1)), max(ylims_gamma(:,2))];
ylim(ax_all(1), shared_alpha); ylim(ax_all(3), shared_alpha);
ylim(ax_all(2), shared_gamma); ylim(ax_all(4), shared_gamma);

sgtitle({'\alpha (retinal) and \gamma (post-retinal) gain factors', ...
         '\alpha=1: propagation | \alpha>1: exacerbation | \alpha<1: compensation', ...
         '\gamma=1: on simulated line | \gamma>1: compensation | \gamma<1: exacerbation', ...
         sprintf('Bootstrap median \\pm 95%% CI (n=%d) | * p<0.05 ** p<0.01 *** p<0.001 vs. H_0: factor=1', N_BOOT)}, ...
        'FontSize', 11, 'FontWeight', 'bold');

save_dir = fullfile(pwd, 'figures');
if ~isfolder(save_dir); mkdir(save_dir); end
exportgraphics(fig, fullfile(save_dir, 'alpha_gamma_factors.png'), 'Resolution', 150);
fprintf('\nFigure saved as %s\n', fullfile(save_dir, 'alpha_gamma_factors.png'));

%% ── Local helper: interpretation of a factor given its CI ───────────────
function s = interp_factor(~, ci)
% alpha > 1: retinal circuit amplifies signal beyond passive input loss
%            -> compensation (preserves asymmetry despite cone loss)
% alpha < 1: retinal circuit fails to maintain signal
%            -> exacerbation (asymmetry drops more than input loss predicts)
% Same logic for gamma vs. the post-retinal transfer function.
if ci(1) > 1
    s = 'compensation';
elseif ci(2) < 1
    s = 'exacerbation';
else
    s = 'propagation (CI includes 1)';
end
end