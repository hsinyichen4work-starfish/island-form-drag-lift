%% added_mass_lift.m
% Compare the added-mass force with the lift (cross-flow form drag).
%
%   F_AM   = M_a * dU/dt,  M_a = C_M * rho * V   (theoretical, see added_mass_recal.m)
%   lift   = cross-flow component of the force, positive to the LEFT of the flow
%            (counterclockwise), same convention as C_L in figure8_cd_cl.m:
%            F_lift = Im( F * conj(U/|U|) ) = |F| sin(theta_F - theta_U)
%   F_AM,cross = Im( F_AM * conj(U/|U|) )   (cross-flow part of the added-mass force)
%
% Velocity: raw 12-hourly on-platform velocity; dU/dt by central differences.
% Data: 2016 onward, |U| > 0.01 m/s (as in figure8_cd_cl.m) for 12-h steps;
% 12-day windows (6-d step) with |Ubar| >= 0.03 m/s, lift relative to mean flow.

if ~exist('FORCE', 'var'), FORCE = 'BT'; end    % 'BT' or 'total'
if ~exist('H', 'var'),     H = 33; end          % m
clearvars -except FORCE H; clc; close all;
dataDir = drag_data_dir();   % set in functions/drag_data_dir.m
if isempty(dataDir), dataDir = pwd; end
outDir = fullfile(dataDir, 'addedmass', 'lift');
if ~exist(outDir, 'dir'), mkdir(outDir); end

VUP  = load(fullfile(dataDir, 'upstream_velocity_no_tide_his.mat'));
DRAG = load(fullfile(dataDir, 'drag_calculation.mat'));
time = VUP.time(:);
U    = VUP.on_plat_u(:) + 1i*VUP.on_plat_v(:);
switch FORCE
    case 'BT',    F = DRAG.BT_X(:) + 1i*DRAG.BT_Y(:);
    case 'total', F = (DRAG.BT_X(:) + 1i*DRAG.BT_Y(:)) + (DRAG.BC_X(:) + 1i*DRAG.BC_Y(:)) * 9.81;
end
Flab = sprintf('F_{%s}', FORCE);

%% Theoretical added mass (cone, direction-averaged ellipse)
rho = 1025;  L = 30e3;  W = 15e3;
R_b = L/2;   a = L/2;   b = W/2;
shape = {'cone (C_M = 2)', 'ellipse, direction mean (C_M = 2.25)'};
V   = [pi*R_b^2*H/3, pi*a*b*H];
C_M = 1 + [1, (b/a + a/b)/2];
M_a = C_M .* rho .* V;

%% Acceleration and force components relative to the flow
tsec = (time - time(1)) * 86400;
dUdt = gradient(real(U), tsec) + 1i*gradient(imag(U), tsec);
FAM  = M_a .* dUdt;                                   % [N x 2]
use  = year(datetime(time, 'ConvertFrom', 'datenum')) > 2015 & abs(U) > 0.01;
uh   = U ./ abs(U);                                   % unit flow direction
Flift   = imag(F   .* conj(uh));                      % lift, + to the left
FAMx    = imag(FAM .* conj(uh));                      % cross-flow added mass, + to the left

fprintf('%s lift vs cross-flow F_AM, every 12 h, 2016 onward, |U| > 0.01 (N = %d)\n', FORCE, sum(use));
for s = 1:2
    R = corrcoef(Flift(use), FAMx(use,s));
    fprintf('  %-38s M_a = %.2e kg  r = %.2f  median F_AM,x = %+.2e  median lift = %+.2e N\n', ...
        shape{s}, M_a(s), R(1,2), median(FAMx(use,s)), median(Flift(use)));
end

%% 12-day window means (12 d windows, 6 d step, |Ubar| >= 0.03 m/s; as added_mass_recal.m)
% lift and F_AM,cross are taken relative to the window-mean flow direction
ws = datenum(2016,1,1) : 6 : (time(end) - 12);
nw = numel(ws);
Ub = nan(nw,1);  Fm = nan(nw,1);  FAMm = nan(nw,2);
for i = 1:nw
    w = time >= ws(i) & time < ws(i) + 12;
    Ub(i) = mean(U(w));  Fm(i) = mean(F(w));  FAMm(i,:) = mean(FAM(w,:), 1);
end
kw   = abs(Ub) >= 0.03;
ubh  = Ub ./ abs(Ub);
Flift12 = imag(Fm .* conj(ubh));
FAMx12  = imag(FAMm .* conj(ubh));
fprintf('\n12-day windows (%d of %d with |Ubar| >= 0.03 m/s):\n', sum(kw), nw);
for s = 1:2
    R = corrcoef(Flift12(kw), FAMx12(kw,s));
    fprintf('  %-38s r = %.2f  median |F_AM12,x| = %.2e  median |lift12| = %.2e N  ratio %.3f\n', ...
        shape{s}, R(1,2), median(abs(FAMx12(kw,s))), median(abs(Flift12(kw))), ...
        median(abs(FAMx12(kw,s))) / median(abs(Flift12(kw))));
end

%% Figure: (a) every 12 h, (b) 12-day window means
cS  = {[0.85 0.33 0.1], [0.4940 0.1840 0.5560]};
Xp  = {Flift(use), Flift12(kw)};
Yp  = {FAMx(use,:), FAMx12(kw,:)};
nb  = [10 5];                                         % bins (deciles / quintiles)
ttl = {'(a) every 12-h step', '(b) 12-day window means (lift relative to mean flow)'};
xl  = {[-1 1]*2.5e8, [-1 1]*max(abs(Flift12(kw)))*1.05};
yl  = {[-1 1]*1.5e8, []};
fi = figure(1); clf; fi.Color = 'w'; fi.Position = [50 50 1000 1400];
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for p = 1:2
    nexttile; hold on
    x = Xp{p};  Y = Yp{p};
    qe = prctile(x, linspace(0, 100, nb(p)+1));
    xc = nan(nb(p),1);  yc = nan(nb(p),2);
    for q = 1:nb(p)
        in = x >= qe(q) & x <= qe(q+1);
        xc(q) = median(x(in));  yc(q,:) = median(Y(in,:), 1);
    end
    msz = 8 + 22*(p == 2);  alp = 0.25 + 0.35*(p == 2);
    for s = 1:2
        scatter(x, Y(:,s), msz, cS{s}, 'filled', 'MarkerFaceAlpha', alp, 'HandleVisibility', 'off')
    end
    plot(xl{p}, xl{p}, 'k--', 'LineWidth', 1)
    xline(0, 'k-', 'LineWidth', 0.5, 'HandleVisibility', 'off')
    yline(0, 'k-', 'LineWidth', 0.5, 'HandleVisibility', 'off')
    lg = {'1:1'};
    for s = 1:2
        plot(xc, yc(:,s), '-d', 'Color', cS{s}, 'MarkerFaceColor', cS{s}, 'MarkerSize', 8, 'LineWidth', 2)
        R = corrcoef(x, Y(:,s));
        lg{end+1} = sprintf('%s: binned median (r = %.2f)', shape{s}, R(1,2)); %#ok<SAGROW>
    end
    xlim(xl{p});
    if isempty(yl{p}), ylim([-1 1]*max(abs(Y(:)))*1.1); else, ylim(yl{p}); end
    box on; grid on
    xlabel(sprintf('lift  %s,\\perp  [N]   (+ = left of flow)', Flab))
    ylabel('F_{AM,\perp}  [N]   (+ = left of flow)')
    legend(lg, 'Location', 'northwest', 'FontSize', 12)
    title(sprintf('%s,  N = %d', ttl{p}, numel(x)), 'FontWeight', 'normal')
end
title(tl, sprintf('Cross-flow added-mass force vs lift (H = %d m)', H), 'FontWeight', 'bold')
fontsize(fi, 15, 'points'); set(findobj(fi, 'Type', 'Legend'), 'FontSize', 12)
exportgraphics(fi, fullfile(outDir, sprintf('added_mass_vs_lift_%s.png', FORCE)), 'Resolution', 200);
