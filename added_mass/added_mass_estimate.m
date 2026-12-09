%% added_mass_estimate.m
% Estimate the island's effective added mass from the model form drag.
% Runnable version of CODE/backup_first/addedmass_example_code.m using only
% files in this folder (upstream_velocity_no_tide_his.mat, drag_calculation.mat).
%
% Drag term   : quasi-steady drag from the 12-day running-mean on-platform
%               velocity (VEL_MODE = 'lp12'), so NIO unsteadiness is not
%               counted in both the drag and the added-mass terms.
%               VEL_MODE = 'inst' reproduces the template (instantaneous u).
% Acceleration: from U' = U_plat - 12-day running mean (all variability shorter
%               than 12 days; ACC_MODE = 'hp12'), the same fluctuation that
%               C_Dt and F_fluc use. ACC_MODE = 'bp39' uses the 3-9 day band.
% Method A: remove quasi-steady drag (median C_D) and project the residual
%           force onto the acceleration -> scalar M_A.
% Method B: least squares  F_x = Cd_x*q_x + Mxx*du/dt + Mxy*dv/dt  (same for y)
%           -> 2x2 added-mass matrix and fit skill R^2.
% Done for F_BT, F_BC and F_BT + F_BC.
%
% Notes
% - The template's Aref = L30m_isobath*30 was never defined; here Aref = L*H
%   (30 km x 60 m), the same area as the C_D / C_L in figure8_cd_cl.m.
%   M_A [kg] does not depend on Aref (Cd0*Aref is fixed by the data); only the
%   nondimensional coefficient depends on the reference volume, so two common
%   choices are printed.
% - The model form drag includes the ambient pressure gradient that drives the
%   flow (Froude-Krylov part), so the fitted coefficient is an inertia
%   coefficient C_M = 1 + C_a.
% - Same data selection as figure 8: 2016 onward (plus |U| > Umin).

if ~exist('VEL_MODE', 'var'), VEL_MODE = 'lp12'; end   % 'lp12' or 'inst'
if ~exist('ACC_MODE', 'var'), ACC_MODE = 'hp12'; end   % 'hp12' (U - 12-d mean) or 'bp39' (3-9 d band)
clearvars -except VEL_MODE ACC_MODE; clc; close all;
dataDir = drag_data_dir();   % set in functions/drag_data_dir.m
if isempty(dataDir), dataDir = pwd; end

VUP  = load(fullfile(dataDir, 'upstream_velocity_no_tide_his.mat'));
DRAG = load(fullfile(dataDir, 'drag_calculation.mat'));
time  = VUP.time(:);
uplat = VUP.on_plat_u(:);  vplat = VUP.on_plat_v(:);
F.BT  =  DRAG.BT_X(:) + 1i*DRAG.BT_Y(:);
F.BC  = (DRAG.BC_X(:) + 1i*DRAG.BC_Y(:)) * 9.81;
F.Total = F.BT + F.BC;

%% Parameters
rho   = 1025;              % kg/m^3
L     = 30e3; H = 60; width = 15e3;
Aref  = L * H;             % m^2 (as in figure 8)
Vref  = {'L*H*L (template)',     L*H*L;      % 5.4e10 m^3
         'L*H*width (roughly.m)', L*H*width}; % 2.7e10 m^3
Umin  = 0.03;              % m/s weak-flow mask (template value)
band  = [9 3];             % days, NIO band for the acceleration
T_avg = 12;                % days, running mean for the quasi-steady drag velocity

%% Acceleration from the fluctuation velocity U'
tsec = (time - time(1)) * 86400;
dt   = median(diff(tsec));
fs_cpd = 86400 / dt;                                   % samples per day
[b, a] = butter(4, (1./band) / (fs_cpd/2), 'bandpass');
switch ACC_MODE
    case 'bp39'   % 3-9 day band-pass
        u_nio = filtfilt(b, a, uplat);
        v_nio = filtfilt(b, a, vplat);
    case 'hp12'   % everything shorter than 12 days: U - 12-day running mean
        nhp = round(T_avg*86400/dt);
        u_nio = uplat - movmean(uplat, nhp);
        v_nio = vplat - movmean(vplat, nhp);
end
dudt  = gradient(u_nio, tsec);
dvdt  = gradient(v_nio, tsec);
acc2  = dudt.^2 + dvdt.^2;

% velocity used in the quasi-steady drag term
switch VEL_MODE
    case 'lp12'   % 12-day centred running mean (24 samples at 12 h)
        nwin = round(T_avg*86400/dt);
        ud = movmean(uplat, nwin);  vd = movmean(vplat, nwin);
    case 'inst'   % instantaneous (template)
        ud = uplat;  vd = vplat;
end
U    = hypot(ud, vd);
use  = year(datetime(time, 'ConvertFrom', 'datenum')) > 2015;
mask = use & U > Umin & isfinite(U) & isfinite(dudt) & isfinite(dvdt);

%% Fit for each force
names = fieldnames(F);
R = table('Size', [numel(names) 12], ...
    'VariableTypes', [{'string'}, repmat({'double'}, 1, 11)], ...
    'VariableNames', {'force','Cd0','MA_A_kg','Cd_x','Cd_y','Mxx','Mxy','Myx','Myy', ...
                      'R2x','R2y','MA_B_kg'});
fit = struct();
for k = 1:numel(names)
    Dx = real(F.(names{k}));  Dy = imag(F.(names{k}));

    % --- Method A: residual after quasi-steady drag, projected on acceleration
    Dpar   = (Dx.*ud + Dy.*vd) ./ U;
    Cd0    = median(Dpar(mask) ./ (0.5*rho*Aref*U(mask).^2), 'omitnan');
    Dres_x = Dx - 0.5*rho*Aref*Cd0 .* U .* ud;
    Dres_y = Dy - 0.5*rho*Aref*Cd0 .* U .* vd;
    MA_t   = (Dres_x.*dudt + Dres_y.*dvdt) ./ acc2;
    MA_A   = median(MA_t(mask & acc2 > 0), 'omitnan');

    % --- Method B: least-squares quadratic drag + added-mass matrix
    q_x = 0.5*rho*Aref .* U .* ud;
    q_y = 0.5*rho*Aref .* U .* vd;
    Xx = [q_x(mask), dudt(mask), dvdt(mask)];  bx = scaled_lsq(Xx, Dx(mask));
    Xy = [q_y(mask), dudt(mask), dvdt(mask)];  by = scaled_lsq(Xy, Dy(mask));
    R2x = 1 - sum((Dx(mask) - Xx*bx).^2) / sum((Dx(mask) - mean(Dx(mask))).^2);
    R2y = 1 - sum((Dy(mask) - Xy*by).^2) / sum((Dy(mask) - mean(Dy(mask))).^2);
    MA  = [bx(2) bx(3); by(2) by(3)];
    MA_B = trace(MA)/2;                        % isotropic part of the matrix
    % skill of the drag-only fit, to show what the added-mass term adds
    r2 = @(y, yh) 1 - sum((y - yh).^2) / sum((y - mean(y)).^2);
    R2x0 = r2(Dx(mask), q_x(mask) * (q_x(mask) \ Dx(mask)));
    R2y0 = r2(Dy(mask), q_y(mask) * (q_y(mask) \ Dy(mask)));
    fprintf('%-6s R^2 drag-only x %.2f y %.2f  ->  with M_A x %.2f y %.2f\n', ...
        names{k}, R2x0, R2y0, R2x, R2y);

    R(k,:) = {names{k}, Cd0, MA_A, bx(1), by(1), MA(1,1), MA(1,2), MA(2,1), MA(2,2), ...
              R2x, R2y, MA_B};
    fit.(names{k}) = struct('Dx', Dx, 'Dy', Dy, 'Dx_hat', Xx*bx, 'Dy_hat', Xy*by);
end

%% Print
fprintf('\nVEL_MODE = %s (drag-term velocity)\n', VEL_MODE);
fprintf('N valid samples = %d (2016+, |U| > %.2f m/s), accel. mode %s\n', ...
    sum(mask), Umin, ACC_MODE);
fprintf('rms |dU/dt| = %.2e m/s^2\n\n', sqrt(mean(acc2(mask))));
disp(R)
for j = 1:size(Vref,1)
    fprintf('\nNondimensional M_A/(rho*V), V = %s = %.1e m^3\n', Vref{j,1}, Vref{j,2});
    for k = 1:numel(names)
        fprintf('  %-6s  Method A: %7.2f   Method B (mean diag): %7.2f\n', names{k}, ...
            R.MA_A_kg(k)/(rho*Vref{j,2}), R.MA_B_kg(k)/(rho*Vref{j,2}));
    end
end
sfx = ''; if ~strcmp(VEL_MODE, 'lp12'), sfx = ['_' VEL_MODE]; end
if ~strcmp(ACC_MODE, 'hp12'), sfx = [sfx '_' ACC_MODE]; end
writetable(R, fullfile(dataDir, ['added_mass_estimate' sfx '.csv']));

%% Diagnostic figure: observed vs Method-B fitted x and y force
fi = figure(1); clf; fi.Color = 'w'; fi.Position = [50 50 1200 800];
tl = tiledlayout(numel(names), 2, 'Padding', 'compact', 'TileSpacing', 'compact');
tm = time(mask);
for k = 1:numel(names)
    f = fit.(names{k});
    comp = {'x', f.Dx(mask), f.Dx_hat, R.R2x(k); 'y', f.Dy(mask), f.Dy_hat, R.R2y(k)};
    for c = 1:2
        nexttile; hold on
        plot(tm, comp{c,2}, '.', 'Color', [0.6 0.6 0.6], 'MarkerSize', 5)
        plot(tm, comp{c,3}, '.', 'Color', [0.85 0.33 0.1], 'MarkerSize', 5)
        title(sprintf('%s  F_%s   R^2 = %.2f', names{k}, comp{c,1}, comp{c,4}))
        datetick('x', 'mmm yy', 'keeplimits'); ylabel('[N]'); box on
    end
end
legend('model form drag', 'fit: C_D q + M_A dU/dt', 'Location', 'best')
exportgraphics(fi, fullfile(dataDir, ['added_mass_fit' sfx '.png']), 'Resolution', 200);

%% Time series: model form drag vs added-mass force only (Method A M_A)
% F_AM = M_A * dU/dt, with dU/dt from the 3-9 day band velocity.
% Shown for 2016 onward (no speed mask: the added-mass force needs no |U| cut).
fi2 = figure(2); clf; fi2.Color = 'w'; fi2.Position = [50 50 1300 850];
tiledlayout(numel(names), 2, 'Padding', 'compact', 'TileSpacing', 'compact');
tt = time(use);
cAM = [0.85 0.33 0.1];
for k = 1:numel(names)
    Fk  = F.(names{k});
    MAk = R.MA_A_kg(k);
    comp = {'x', real(Fk), dudt; 'y', imag(Fk), dvdt};
    for c = 1:2
        nexttile; hold on
        Fam = MAk * comp{c,3};
        plot(tt, comp{c,2}(use), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8)
        plot(tt, Fam(use), '-', 'Color', cAM, 'LineWidth', 1)
        yline(0, 'k-', 'LineWidth', 0.3, 'HandleVisibility', 'off')
        rr = std(Fam(use)) / std(comp{c,2}(use));
        title(sprintf('%s  F_%s     M_A = %.1e kg,  std(F_{AM})/std(F) = %.2f', ...
            names{k}, comp{c,1}, MAk, rr))
        xlim(tt([1 end])); datetick('x', 'mmm yy', 'keeplimits'); ylabel('[N]'); box on
    end
end
legend('model form drag', 'added-mass force  M_A dU/dt', 'Location', 'best')
exportgraphics(fi2, fullfile(dataDir, ['added_mass_timeseries' sfx '.png']), 'Resolution', 200);

%% NIO-band comparison: envelope of NIO form drag vs envelope of added-mass force
% Both series band-passed to 3-9 days, envelope = |hilbert(.)| (instantaneous
% amplitude). Ratio = env(F_AM) / env(F_NIO) at each time.
fi3 = figure(3); clf; fi3.Color = 'w'; fi3.Position = [50 50 1300 850];
tiledlayout(numel(names), 2, 'Padding', 'compact', 'TileSpacing', 'compact');
Env = table('Size', [2*numel(names) 6], ...
    'VariableTypes', {'string','string','double','double','double','double'}, ...
    'VariableNames', {'force','comp','median_env_ratio','env_ratio_p25','env_ratio_p75','std_ratio_band'});
row = 0;
for k = 1:numel(names)
    Fk  = F.(names{k});  MAk = R.MA_A_kg(k);
    comp = {'x', real(Fk), dudt; 'y', imag(Fk), dvdt};
    for c = 1:2
        Fnio = filtfilt(b, a, comp{c,2});                  % NIO-band form drag
        Fam  = filtfilt(b, a, MAk * comp{c,3});            % added-mass force (same band)
        eF   = abs(hilbert(Fnio));  eA = abs(hilbert(Fam));
        rat  = eA(use) ./ eF(use);
        row = row + 1;
        Env(row,:) = {names{k}, comp{c,1}, median(rat), prctile(rat,25), prctile(rat,75), ...
                      std(Fam(use)) / std(Fnio(use))};
        nexttile; hold on
        plot(tt, Fnio(use), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5)
        plot(tt, eF(use),   '-', 'Color', [0.2 0.2 0.2],   'LineWidth', 1.2)
        plot(tt, eA(use),   '-', 'Color', cAM,             'LineWidth', 1.2)
        title(sprintf('%s  F_%s   median env(F_{AM})/env(F_{NIO}) = %.2f', ...
            names{k}, comp{c,1}, median(rat)))
        xlim(tt([1 end])); datetick('x', 'mmm yy', 'keeplimits'); ylabel('[N]'); box on
    end
end
legend('NIO-band form drag', 'envelope: NIO form drag', 'envelope: added-mass force', ...
    'Location', 'best')
exportgraphics(fi3, fullfile(dataDir, ['added_mass_envelope' sfx '.png']), 'Resolution', 200);
fprintf('\nNIO band (%d-%d d): added-mass force vs NIO form drag\n', band(2), band(1));
disp(Env)

%% 12-day window means (manuscript Sec. 4.2 windows: 12 d, 6-d step, |Ubar| >= 0.03)
% Does added mass contribute to the TIME-MEAN drag, or does it average out?
%   ratio_AM  = |<F_AM>| / |<F_total>|
%   enh       = |<U|U|>| / |<U>|^2            (= C_Dbar / C_Dt)
%   frac_fluc = 1 - |<U>|^2 / |<U|U|>|         (share of momentum flux from fluctuations)
%   F_fluc    = frac_fluc * |<F_total>|         (fluctuation drag)
% <.> = 12-day window mean. Total force, Method-A M_A.
Uc   = uplat + 1i*vplat;
FamT = R.MA_A_kg(strcmp(R.force, "Total")) * (dudt + 1i*dvdt);
ws   = datenum(2016,1,1) : 6 : (time(end) - 12);
[Fmean, FAMmean, ratio_AM, enh, frac_fluc, Ubar] = deal(nan(numel(ws), 1));
for i = 1:numel(ws)
    w  = time >= ws(i) & time < ws(i) + 12;
    Fm = mean(F.Total(w));  Fa = mean(FamT(w));
    Ub = mean(Uc(w));       UU = mean(Uc(w) .* abs(Uc(w)));
    Fmean(i) = abs(Fm);  FAMmean(i) = abs(Fa);  Ubar(i) = abs(Ub);
    ratio_AM(i)  = abs(Fa) / abs(Fm);
    enh(i)       = abs(UU) / abs(Ub)^2;
    frac_fluc(i) = 1 - abs(Ub)^2 / abs(UU);
end

((diff(uplat)/(12*3600).^2) + (diff(vplat)/(12*3600)^2)).^0.5

kw = Ubar >= 0.03;
fprintf('\n12-day windows (%d of %d with |Ubar| >= 0.03 m/s), total force:\n', sum(kw), numel(kw));
fprintf('  |<F_AM>| / |<F_total>|      median %.3f  (p90 %.3f)\n', median(ratio_AM(kw)), prctile(ratio_AM(kw), 90));
fprintf('  |<U|U|>| / |<U>|^2          median %.2f  (p75 %.2f, p90 %.2f)\n', median(enh(kw)), prctile(enh(kw), 75), prctile(enh(kw), 90));
fprintf('  share of flux from fluct.   median %.2f\n', median(frac_fluc(kw)));

fi4 = figure(4); clf; fi4.Color = 'w'; fi4.Units = 'pixels'; fi4.Position = [50 50 1500 620];
tl4 = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'loose');
tw = ws(kw) + 6;
% (a) time series of window means
nexttile([1 2]); hold on
plot(tw, Fmean(kw),                 '-o', 'Color', [0.35 0.35 0.35], 'MarkerFaceColor', [0.35 0.35 0.35], 'MarkerSize', 4, 'LineWidth', 1.2)
plot(tw, frac_fluc(kw) .* Fmean(kw), '-o', 'Color', [0.0667 0.4431 0.7451], 'MarkerFaceColor', [0.0667 0.4431 0.7451], 'MarkerSize', 4, 'LineWidth', 1.2)
plot(tw, FAMmean(kw),               '-o', 'Color', cAM, 'MarkerFaceColor', cAM, 'MarkerSize', 4, 'LineWidth', 1.2)
xlim([datenum(2016,1,1) datenum(2018,12,1)]); datetick('x', 'mmm yy', 'keeplimits')
ylabel('12-day mean force [N]'); box on; grid on
legend('|\langleF_{total}\rangle|  mean form drag', ...
       'F_{fluc}  fluctuation drag', ...
       '|\langleF_{AM}\rangle|  mean added-mass force', 'Location', 'northwest')
title('(a) 12-day window means')
% (b) distributions of the two ratios
nexttile; hold on
edges = 0:0.05:1;
histogram(ratio_AM(kw),  edges, 'FaceColor', cAM, 'FaceAlpha', 0.8, 'EdgeColor', 'w')
histogram(frac_fluc(kw), edges, 'FaceColor', [0.0667 0.4431 0.7451], 'FaceAlpha', 0.6, 'EdgeColor', 'w')
xline(median(ratio_AM(kw)),  '-', 'Color', cAM, 'LineWidth', 2)
xline(median(frac_fluc(kw)), '-', 'Color', [0.0667 0.4431 0.7451], 'LineWidth', 2)
xlabel('fraction of mean drag'); ylabel('number of windows'); box on
legend(sprintf('|\\langleF_{AM}\\rangle| / |\\langleF\\rangle| (median %.2f)', median(ratio_AM(kw))), ...
       sprintf('F_{fluc} / |\\langleF\\rangle| (median %.2f)', median(frac_fluc(kw))), 'Location', 'northeast')
title('(b) distributions')
fontsize(fi4, 15, 'points')
exportgraphics(fi4, fullfile(dataDir, ['added_mass_window' sfx '.png']), 'Resolution', 200);

%% ===================== local functions =====================
function b = scaled_lsq(X, y)
% least squares with column scaling (q ~ 1e7 and dU/dt ~ 1e-6 differ by ~13
% orders of magnitude; unscaled, X\y is numerically rank deficient)
    s = std(X, 0, 1);
    b = (X ./ s) \ y;
    b = b(:) ./ s(:);
end
