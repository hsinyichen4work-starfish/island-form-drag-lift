%% added_mass_recal.m
% Inertial (added-mass) force on the island from a THEORETICAL added mass,
% not fitted to the model form drag (cf. Methods A/B in added_mass_estimate.m).
%
%   F_AM = M_a * dU'/dt,     M_a = C_M * rho0 * V,     C_M = 1 + C_a
%
% C_M (not C_a): the island is fixed and the ambient flow accelerates, so the
% inertial force includes the Froude-Krylov part (the "1"). The model form drag
% is a bottom-pressure integral and contains that part too.
%
% Two idealised island shapes (strip theory, horizontal flow past a vertical body):
%   1) full cone        : base radius R_b at depth H, apex at the surface
%                         V = pi*R_b^2*H/3,  C_a = 1        -> C_M = 2
%   2) elliptic cylinder: semi-axes a = L/2 (long) and b = W/2 (short), depth H,
%                         V = pi*a*b*H, C_a set by flow direction (ELL_DIR):
%      'along'  : flow along the long axis (hits the short side)  C_a = b/a
%      'across' : flow across the long axis (hits the long side)  C_a = a/b
%      'avg'    : mean of the two directions                      C_a = (b/a + a/b)/2
%                 (= isotropic part of the added-mass tensor, suits rotating NIO flow)
% Both M_a are applied as scalars (isotropic) to both velocity components.
%
% Acceleration (ACC_MODE):
%   'raw12h' : dU/dt from the raw 12-hourly on-platform velocity (no filtering)
%   'hp12d'  : U' = U_plat - 12-day running mean, as in added_mass_estimate.m
% H = 33 m: the isobath that bounds the drag-integration region (figure5.m).

if ~exist('ACC_MODE', 'var'), ACC_MODE = 'raw12h'; end
if ~exist('H', 'var'),        H = 33; end           % m
if ~exist('FORCE', 'var'),    FORCE = 'total'; end  % 'total' (BT + BC) or 'BT'
if ~exist('DO_WINDOW', 'var'), DO_WINDOW = false; end % true: also 12-day window means + figure
if ~exist('THR_PCT', 'var'),   THR_PCT = 0; end       % per-step figure: keep steps with |F| > this percentile of |F|
if ~exist('ENV_DAYS', 'var'),  ENV_DAYS = 6; end      % running-rms envelope length [days]
if ~exist('ELL_DIR', 'var'),   ELL_DIR = 'along'; end % ellipse flow direction: 'along', 'across' or 'avg'
clearvars -except ACC_MODE H FORCE DO_WINDOW THR_PCT ENV_DAYS ELL_DIR; clc; close all;
dataDir = drag_data_dir();   % set in functions/drag_data_dir.m
if isempty(dataDir), dataDir = pwd; end

VUP  = load(fullfile(dataDir, 'upstream_velocity_no_tide_his.mat'));
DRAG = load(fullfile(dataDir, 'drag_calculation.mat'));
time  = VUP.time(:);
uplat = VUP.on_plat_u(:);  vplat = VUP.on_plat_v(:);
switch FORCE   % Ftot = the form drag F_AM is compared against
    case 'total', Ftot = (DRAG.BT_X(:) + 1i*DRAG.BT_Y(:)) + (DRAG.BC_X(:) + 1i*DRAG.BC_Y(:)) * 9.81;
    case 'BT',    Ftot =  DRAG.BT_X(:) + 1i*DRAG.BT_Y(:);
end

%% Geometry and theoretical added mass
rho = 1025;            % kg/m^3
L   = 30e3; width = 15e3;
R_b = L/2;             % cone base radius [m]
a   = L/2;  b = width/2;   % ellipse semi-axes: a long, b short [m]
T_avg = 12;            % days, high-pass cutoff for U'

switch ELL_DIR
    case 'along',  Ca_ell = b/a;             ellLab = 'ellipse (along axis)';
    case 'across', Ca_ell = a/b;             ellLab = 'ellipse (across axis)';
    case 'avg',    Ca_ell = (b/a + a/b)/2;   ellLab = 'ellipse (direction mean)';
end
shape = {'cone', 'ellipse'};
V   = [pi*R_b^2*H/3,  pi*a*b*H];
C_a = [1,             Ca_ell];
C_M = 1 + C_a;
M_a = C_M .* rho .* V;

fprintf('Theoretical added mass (C_M * rho * V), rho = %d, H = %g m\n', rho, H);
for s = 1:2
    fprintf('  %-8s V = %.2e m^3   C_a = %.2f   C_M = %.2f   M_a = %.2e kg\n', ...
        shape{s}, V(s), C_a(s), C_M(s), M_a(s));
end

%% Acceleration dU'/dt
tsec = (time - time(1)) * 86400;
dt   = median(diff(tsec));
switch ACC_MODE
    case 'raw12h'   % raw 12-hourly velocity, no filtering
        Up = uplat + 1i*vplat;
    case 'hp12d'    % U - 12-day running mean
        nhp = round(T_avg*86400/dt);
        Up  = (uplat - movmean(uplat, nhp)) + 1i*(vplat - movmean(vplat, nhp));
end
dUdt = gradient(real(Up), tsec) + 1i*gradient(imag(Up), tsec);
sfx  = sprintf('_H%d_%s', H, ACC_MODE);
if ~strcmp(FORCE, 'total'), sfx = [sfx '_' FORCE]; end
if ~strcmp(ELL_DIR, 'along'), sfx = [sfx '_ell' ELL_DIR]; end
Flab = sprintf('F_{%s}', FORCE);     % TeX label for the force used, e.g. F_{BT}
% outputs: addedmass/ (BT etc.), addedmass/total/ (total force)
outDir = fullfile(dataDir, 'addedmass');
if strcmp(FORCE, 'total'), outDir = fullfile(outDir, 'total'); end
if ~exist(outDir, 'dir'), mkdir(outDir); end
fprintf('FORCE = %s, ACC_MODE = %s, dt = %.0f h\n', FORCE, ACC_MODE, dt/3600);

FAM = M_a .* dUdt;     % [N x 2] complex: column 1 cone, column 2 ellipse

use = year(datetime(time, 'ConvertFrom', 'datenum')) > 2015;   % 2016 onward, as before
fprintf('\nInstantaneous, 2016 onward (N = %d):\n', sum(use));
fprintf('  rms |dU''/dt| = %.2e m/s^2,  rms |F_%s| = %.2e N\n', ...
    rms(abs(dUdt(use))), FORCE, rms(abs(Ftot(use))));
for s = 1:2
    fprintf('  %-8s rms |F_AM| = %.2e N   rms|F_AM|/rms|F| = %.2f\n', shape{s}, ...
        rms(abs(FAM(use,s))), rms(abs(FAM(use,s))) / rms(abs(Ftot(use))));
end

%% Per-time-step ratio (every 12 h, no window average)
%   r_mag  = |F_AM(t)| / |F(t)|                    magnitude ratio
%   r_proj = (F_AM . F) / |F|^2                    signed fraction of F along F_AM
%   VE     = 1 - var(F - F_AM) / var(F)            variance of F explained by F_AM
Fu     = Ftot(use);
r_mag  = abs(FAM(use,:)) ./ abs(Fu);
r_proj = real(FAM(use,:) .* conj(Fu)) ./ abs(Fu).^2;
VE     = 1 - sum(abs(Fu - FAM(use,:)).^2, 1) ./ sum(abs(Fu - mean(Fu)).^2);
fprintf('\nPer 12-h step, 2016 onward (N = %d):\n', numel(Fu));
for s = 1:2
    fprintf(['  %-8s |F_AM|/|F|: median %.2f (IQR %.2f-%.2f, %.0f%% of steps > 1)   ' ...
             '(F_AM.F)/|F|^2: median %+.2f   var. explained %+.2f\n'], shape{s}, ...
        median(r_mag(:,s)), prctile(r_mag(:,s),25), prctile(r_mag(:,s),75), ...
        100*mean(r_mag(:,s) > 1), median(r_proj(:,s)), VE(s));
end

% Sensitivity to a drag threshold: keep only steps with |F| above the p-th percentile
pcts = [0 10 25 50];
T = table('Size', [numel(pcts)*2 8], ...
    'VariableTypes', [{'string','double','double','double'}, repmat({'double'},1,4)], ...
    'VariableNames', {'shape','thr_pct','thr_N','n_kept','median_ratio','mean_ratio', ...
                      'frac_gt1','mean_proj'});
row = 0;
fprintf('\nDrag threshold sensitivity (|F| > p-th percentile of |F|):\n');
fprintf('  %-8s %5s %10s %6s %8s %8s %6s %10s\n', 'shape', 'p', '|F| thr', 'N', 'median', 'mean', '>1', 'mean proj');
for s = 1:2
    for p = pcts
        thr  = prctile(abs(Fu), p) * (p > 0);
        keep = abs(Fu) > thr;
        row  = row + 1;
        T(row,:) = {shape{s}, p, thr, sum(keep), median(r_mag(keep,s)), mean(r_mag(keep,s)), ...
                    mean(r_mag(keep,s) > 1), mean(r_proj(keep,s))};
        fprintf('  %-8s %5d %10.2e %6d %8.2f %8.2f %5.0f%% %+10.2f\n', shape{s}, p, thr, sum(keep), ...
            median(r_mag(keep,s)), mean(r_mag(keep,s)), 100*mean(r_mag(keep,s) > 1), mean(r_proj(keep,s)));
    end
end
writetable(T, fullfile(outDir, ['added_mass_recal_threshold' sfx '.csv']));

% steps kept in the per-step figure
thrF  = prctile(abs(Fu), THR_PCT) * (THR_PCT > 0);
keepF = abs(Fu) > thrF;
if THR_PCT > 0, sfxF = sprintf('%s_thr%d', sfx, THR_PCT); else, sfxF = sfx; end

fi3 = figure(3); clf; fi3.Color = 'w'; fi3.Position = [50 50 1500 900];
tiledlayout(2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
cS = {[0.85 0.33 0.1], [0.4940 0.1840 0.5560]};
tu = time(use);  rk = r_mag;  rk(~keepF,:) = NaN;      % dropped steps -> gaps
% (a) force magnitudes at every 12-h step
nexttile([1 3]); hold on
plot(tu, abs(Fu),         '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.9)
plot(tu, abs(FAM(use,1)), '-', 'Color', cS{1}, 'LineWidth', 0.9)
plot(tu, abs(FAM(use,2)), '-', 'Color', cS{2}, 'LineWidth', 0.9)
lg3 = {sprintf('|%s|', Flab), '|F_{AM}|  cone', ['|F_{AM}|  ' ellLab]};
if THR_PCT > 0
    yline(thrF, 'k--', 'LineWidth', 1);
    lg3{end+1} = sprintf('drag threshold p%d = %.1e N', THR_PCT, thrF);
end
xlim(tu(1) + [0 1065]); datetick('x', 'mmm yy', 'keeplimits')
ylabel('force magnitude [N]'); box on; grid on
legend(lg3, 'Location', 'northwest')
title('(a) force magnitude at every 12-h step')
% (b) ratio
nexttile([1 2]); hold on
plot(tu, rk(:,1), '-', 'Color', cS{1}, 'LineWidth', 0.6)
plot(tu, rk(:,2), '-', 'Color', cS{2}, 'LineWidth', 0.6)
yline(1, 'k--', 'HandleVisibility', 'off')
set(gca, 'YScale', 'log'); ylim([5e-3 2e1])
xlim(tu(1) + [0 1065]); datetick('x', 'mmm yy', 'keeplimits')
ylabel(sprintf('|F_{AM}| / |%s|', Flab)); box on; grid on
legend('cone', ellLab, 'Location', 'northwest')
if THR_PCT > 0
    title(sprintf('(b) ratio, |%s| > p%d: %d of %d steps', ...
        Flab, THR_PCT, sum(keepF), numel(keepF)))
else
    title('(b) ratio at every 12-h step')
end
nexttile; hold on
edges = -2.3:0.1:1.3;
lg = cell(1, 2);
for s = 1:2
    rs = r_mag(keepF, s);
    histogram(log10(rs), edges, 'FaceColor', cS{s}, 'FaceAlpha', 0.6 - 0.1*(s-1), 'EdgeColor', 'w')
    xline(log10(median(rs)), '-',  'Color', cS{s}, 'LineWidth', 2,   'HandleVisibility', 'off')
    xline(log10(mean(rs)),   '--', 'Color', cS{s}, 'LineWidth', 1.5, 'HandleVisibility', 'off')
    lg{s} = sprintf('%s: median %.2f, mean %.2f, %.0f%% > 1', shape{s}, median(rs), mean(rs), 100*mean(rs > 1));
end
xline(0, 'k:', 'HandleVisibility', 'off'); xlim(edges([1 end]))
xticks(-2:1); xticklabels({'0.01','0.1','1','10'})
xlabel(sprintf('|F_{AM}| / |%s|   (solid: median, dashed: mean)', Flab)); ylabel('number of 12-h steps'); box on
legend(lg, 'Location', 'northwest', 'FontSize', 11)
title('(c) distribution')
fontsize(fi3, 15, 'points'); set(findobj(fi3, 'Type', 'Legend'), 'FontSize', 11)
exportgraphics(fi3, fullfile(outDir, ['added_mass_recal_inst' sfxF '.png']), 'Resolution', 200);

%% Figure 4: magnitude of form drag and added-mass force vs time (every 12 h)
fi4 = figure(4); clf; fi4.Color = 'w'; fi4.Position = [50 50 1500 520];
hold on
plot(tu, abs(Fu),       '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.9)
plot(tu, abs(FAM(use,1)), '-', 'Color', cS{1}, 'LineWidth', 0.9)
plot(tu, abs(FAM(use,2)), '-', 'Color', cS{2}, 'LineWidth', 0.9)
lg4 = {sprintf('|%s|  model form drag', Flab), ...
       sprintf('|F_{AM}|  cone     (C_M = %.1f, M_a = %.1e kg)', C_M(1), M_a(1)), ...
       sprintf('|F_{AM}|  %s  (C_M = %.2f, M_a = %.1e kg)', ellLab, C_M(2), M_a(2))};
if THR_PCT > 0
    yline(thrF, 'k--', 'LineWidth', 1);
    lg4{end+1} = sprintf('drag threshold p%d = %.1e N', THR_PCT, thrF);
end
xlim(tu(1) + [0 1065]); datetick('x', 'mmm yy', 'keeplimits')
ylabel('force magnitude [N]'); box on; grid on
legend(lg4, 'Location', 'northwest')
title(sprintf('12-h form drag vs added-mass force  (H = %d m, %s)', H, ACC_MODE), 'Interpreter', 'none')
fontsize(fi4, 15, 'points')
exportgraphics(fi4, fullfile(outDir, ['added_mass_recal_mag' sfxF '.png']), 'Resolution', 200);

%% Envelope: running rms over ENV_DAYS, env(X)(t) = sqrt(movmean(|X|^2, ENV_DAYS))
% Averages the squared magnitude (not the vector), so oscillations do not cancel;
% it smooths over the near-zero crossings of |F| that make the 12-h ratio jumpy.
nenv  = round(ENV_DAYS*86400/dt);                        % samples (12 at 6 d, 12 h)
envF  = sqrt(movmean(abs(Ftot).^2, nenv));
envAM = sqrt(movmean(abs(FAM).^2,  nenv, 1));
eF = envF(use);  eA = envAM(use,:);
r_env = eA ./ eF;
fprintf('\n%g-day running-rms envelope (%d samples), 2016 onward:\n', ENV_DAYS, nenv);
for s = 1:2
    fprintf('  %-8s env|F_AM|/env|F|: median %.2f, mean %.2f (IQR %.2f-%.2f, max %.2f, %.0f%% > 1)\n', ...
        shape{s}, median(r_env(:,s)), mean(r_env(:,s)), prctile(r_env(:,s),25), ...
        prctile(r_env(:,s),75), max(r_env(:,s)), 100*mean(r_env(:,s) > 1));
end
E = table(string(shape(:)), repmat(ENV_DAYS,2,1), median(r_env)', mean(r_env)', ...
    prctile(r_env,25)', prctile(r_env,75)', max(r_env)', ...
    'VariableNames', {'shape','env_days','median_ratio','mean_ratio','p25','p75','max'});
writetable(E, fullfile(outDir, sprintf('added_mass_recal_env%dd%s.csv', ENV_DAYS, sfx)));

fi5 = figure(5); clf; fi5.Color = 'w'; fi5.Position = [50 50 1500 900];
tiledlayout(2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
nexttile([1 3]); hold on
plot(tu, eF,      '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.2)
plot(tu, eA(:,1), '-', 'Color', cS{1}, 'LineWidth', 1.2)
plot(tu, eA(:,2), '-', 'Color', cS{2}, 'LineWidth', 1.2)
xlim(tu(1) + [0 1065]); datetick('x', 'mmm yy', 'keeplimits')
ylabel('envelope [N]'); box on; grid on
legend(sprintf('env |%s|', Flab), 'env |F_{AM}|  cone', ['env |F_{AM}|  ' ellLab], 'Location', 'northwest')
title(sprintf('(a) %g-day running-rms envelope', ENV_DAYS))
nexttile([1 2]); hold on
plot(tu, r_env(:,1), '-', 'Color', cS{1}, 'LineWidth', 1)
plot(tu, r_env(:,2), '-', 'Color', cS{2}, 'LineWidth', 1)
yline(1, 'k--', 'HandleVisibility', 'off')
xlim(tu(1) + [0 1065]); datetick('x', 'mmm yy', 'keeplimits')
ylabel(sprintf('env|F_{AM}| / env|%s|', Flab)); box on; grid on
legend('cone', ellLab, 'Location', 'northwest')
title('(b) envelope ratio')
nexttile; hold on
edges = 0:0.025:max(1, ceil(max(r_env(:))*20)/20);
lg5 = cell(1, 2);
for s = 1:2
    histogram(r_env(:,s), edges, 'FaceColor', cS{s}, 'FaceAlpha', 0.6 - 0.1*(s-1), 'EdgeColor', 'w')
    xline(median(r_env(:,s)), '-',  'Color', cS{s}, 'LineWidth', 2,   'HandleVisibility', 'off')
    xline(mean(r_env(:,s)),   '--', 'Color', cS{s}, 'LineWidth', 1.5, 'HandleVisibility', 'off')
    lg5{s} = sprintf('%s: median %.2f, mean %.2f', shape{s}, median(r_env(:,s)), mean(r_env(:,s)));
end
xlabel('envelope ratio  (solid: median, dashed: mean)'); ylabel('number of 12-h steps'); box on
legend(lg5, 'Location', 'northeast')
title('(c) distribution')
fontsize(fi5, 15, 'points'); set(findobj(fi5, 'Type', 'Legend'), 'FontSize', 11)
exportgraphics(fi5, fullfile(outDir, sprintf('added_mass_recal_env%dd%s.png', ENV_DAYS, sfx)), 'Resolution', 200);

%% Figure 6: |F_AM| vs |F| scatter (no ratio), every 12-h step and envelope
% Same limits on both axes with a 1:1 line; diamonds = median |F_AM| in
% |F| bins (deciles of |F|), to show whether F_AM depends on the drag level.
fi6 = figure(6); clf; fi6.Color = 'w'; fi6.Position = [50 50 1300 1000];
tiledlayout(2, 1, 'Padding', 'compact', 'TileSpacing', 'compact');
pairs = {abs(Fu), abs(FAM(use,:)), '(a) every 12-h step', '|%s|  [N]', '|F_{AM}|  [N]';
         eF,      eA,              sprintf('(b) %g-day running-rms envelope', ENV_DAYS), ...
         'env |%s|  [N]', 'env |F_{AM}|  [N]'};
nameS = {'cone', ellLab};
for p = 1:2
    x = pairs{p,1};  Y = pairs{p,2};
    lim = [0 max([x; Y(:)]) * 1.03];
    qe  = prctile(x, 0:10:100);
    xc  = nan(10,1);  yc = nan(10,2);
    for q = 1:10
        in = x >= qe(q) & x <= qe(q+1);
        xc(q) = median(x(in));  yc(q,:) = median(Y(in,:), 1);
    end
    nexttile; hold on
    for s = 1:2
        scatter(x, Y(:,s), 8, cS{s}, 'filled', 'MarkerFaceAlpha', 0.25, 'HandleVisibility', 'off')
    end
    plot(lim, lim, 'k--', 'LineWidth', 1)
    lgp = {'1:1'};
    for s = 1:2
        plot(xc, yc(:,s), '-d', 'Color', cS{s}, 'MarkerFaceColor', cS{s}, 'MarkerSize', 8, 'LineWidth', 2)
        lgp{end+1} = sprintf('%s: binned median', nameS{s}); %#ok<SAGROW>
    end
    xlim(lim); ylim([0 1.5e8]); box on; grid on
    xlabel(sprintf(pairs{p,4}, Flab)); ylabel(pairs{p,5})
    legend(lgp, 'Location', 'northwest')
    title(pairs{p,3})
end
fontsize(fi6, 15, 'points'); set(findobj(fi6, 'Type', 'Legend'), 'FontSize', 12)
exportgraphics(fi6, fullfile(outDir, sprintf('added_mass_recal_scatter%s.png', sfx)), 'Resolution', 200);

%% 12-day window means (12 d windows, 6 d step, |Ubar| >= 0.03 m/s), only if DO_WINDOW
if DO_WINDOW
Uc = uplat + 1i*vplat;
ws = datenum(2016,1,1) : 6 : (time(end) - 12);
nw = numel(ws);
[Fmean, frac_fluc, Ubar] = deal(nan(nw, 1));
[FAMmean, ratio_AM] = deal(nan(nw, 2));
for i = 1:nw
    w  = time >= ws(i) & time < ws(i) + 12;
    Fm = mean(Ftot(w));
    Ub = mean(Uc(w));  UU = mean(Uc(w) .* abs(Uc(w)));
    Fmean(i) = abs(Fm);  Ubar(i) = abs(Ub);
    frac_fluc(i) = 1 - abs(Ub)^2 / abs(UU);
    FAMmean(i,:) = abs(mean(FAM(w,:), 1));
    ratio_AM(i,:) = FAMmean(i,:) / abs(Fm);
end
kw = Ubar >= 0.03;
fprintf('\n12-day windows (%d of %d with |Ubar| >= 0.03 m/s):\n', sum(kw), nw);
fprintf('  F_fluc / |<F>|              median %.2f\n', median(frac_fluc(kw)));
for s = 1:2
    fprintf('  %-8s |<F_AM>| / |<F>|   median %.3f  (p90 %.3f)\n', shape{s}, ...
        median(ratio_AM(kw,s)), prctile(ratio_AM(kw,s), 90));
end
end

%% Save summary (per 12-h step metrics)
S = table(string(shape(:)), V(:), C_a(:), C_M(:), M_a(:), ...
    (rms(abs(FAM(use,:))) / rms(abs(Ftot(use))))', median(r_mag)', ...
    mean(r_mag > 1)', median(r_proj)', VE', ...
    'VariableNames', {'shape','V_m3','C_a','C_M','M_a_kg','rms_ratio', ...
                      'median_ratio','frac_steps_gt1','median_proj','var_explained'});
disp(S)
writetable(S, fullfile(outDir, ['added_mass_recal' sfx '.csv']));

%% Figure 1: instantaneous F_AM vs model form drag (x and y)
cG = [0.6 0.6 0.6];  cC = [0.85 0.33 0.1];  cE = [0.4940 0.1840 0.5560];
fi1 = figure(1); clf; fi1.Color = 'w'; fi1.Position = [50 50 1300 700];
tiledlayout(2, 1, 'Padding', 'compact', 'TileSpacing', 'compact');
tt = time(use);
comp = {'x', @real; 'y', @imag};
for c = 1:2
    nexttile; hold on
    plot(tt, comp{c,2}(Ftot(use)),  '-', 'Color', cG, 'LineWidth', 0.8)
    plot(tt, comp{c,2}(FAM(use,1)), '-', 'Color', cC, 'LineWidth', 1)
    plot(tt, comp{c,2}(FAM(use,2)), '-', 'Color', cE, 'LineWidth', 1)
    yline(0, 'k-', 'LineWidth', 0.3, 'HandleVisibility', 'off')
    xlim(tt([1 end])); datetick('x', 'mmm yy', 'keeplimits'); ylabel('[N]'); box on
    title(sprintf('F_%s', comp{c,1}))
end
legend(sprintf('model form drag  %s', Flab), ...
    sprintf('F_{AM} cone     (C_M = %.1f, M_a = %.1e kg)', C_M(1), M_a(1)), ...
    sprintf('F_{AM} %s  (C_M = %.2f, M_a = %.1e kg)', ellLab, C_M(2), M_a(2)), ...
    'Location', 'best')
fontsize(fi1, 13, 'points')
exportgraphics(fi1, fullfile(outDir, ['added_mass_recal_timeseries' sfx '.png']), 'Resolution', 200);

if ~DO_WINDOW, return; end

%% Figure 2: 12-day window means and distributions
fi2 = figure(2); clf; fi2.Color = 'w'; fi2.Position = [50 50 1500 620];
tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'loose');
tw = ws(kw) + 6;
cK = [0.35 0.35 0.35];
nexttile([1 2]); hold on
plot(tw, Fmean(kw),     '-o', 'Color', cK, 'MarkerFaceColor', cK, 'MarkerSize', 4, 'LineWidth', 1.2)
plot(tw, FAMmean(kw,1), '-o', 'Color', cC, 'MarkerFaceColor', cC, 'MarkerSize', 4, 'LineWidth', 1.2)
plot(tw, FAMmean(kw,2), '-o', 'Color', cE, 'MarkerFaceColor', cE, 'MarkerSize', 4, 'LineWidth', 1.2)
xlim([datenum(2016,1,1) datenum(2018,12,1)]); datetick('x', 'mmm yy', 'keeplimits')
ylabel('12-day mean force [N]'); box on; grid on
legend(sprintf('|\\langle%s\\rangle|  mean form drag', Flab), ...
       '|\langleF_{AM}\rangle|  cone', ['|\langleF_{AM}\rangle|  ' ellLab], ...
       'Location', 'northwest')
title('(a) 12-day window means')
nexttile; hold on
edges = 0:0.05:1;
histogram(min(ratio_AM(kw,1), 1), edges, 'FaceColor', cC, 'FaceAlpha', 0.7, 'EdgeColor', 'w')
histogram(min(ratio_AM(kw,2), 1), edges, 'FaceColor', cE, 'FaceAlpha', 0.5, 'EdgeColor', 'w')
xline(median(ratio_AM(kw,1)), '-', 'Color', cC, 'LineWidth', 2, 'HandleVisibility', 'off')
xline(median(ratio_AM(kw,2)), '-', 'Color', cE, 'LineWidth', 2, 'HandleVisibility', 'off')
xlabel(sprintf('|\\langleF_{AM}\\rangle| / |\\langle%s\\rangle|  (>1 shown at 1)', Flab))
ylabel('number of windows'); box on
legend(sprintf('cone     (median %.2f)', median(ratio_AM(kw,1))), ...
       sprintf('ellipse  (median %.2f)', median(ratio_AM(kw,2))), 'Location', 'northeast')
title('(b) distributions')
fontsize(fi2, 15, 'points')
exportgraphics(fi2, fullfile(outDir, ['added_mass_recal_window' sfx '.png']), 'Resolution', 200);
