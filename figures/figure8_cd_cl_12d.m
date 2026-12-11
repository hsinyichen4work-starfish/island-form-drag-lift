%% figure8_cd_cl_12d.m
% 12-day version of Figure 8 (figure8_cd_cl.m): drag (C_D) and lift (C_L)
% coefficients from 12-day running means instead of the instantaneous 12-h values.
%   Fbar = 12-day running mean of F.  Two normalisations (set QMODE before running):
%   QMODE = 'stress' (default): time-averaged stress, as C_Dt in figure7.m
%       tau = 12-day running mean of u|u|  (vector),   q = 0.5 rho |tau| L H
%       angles relative to the stress direction th_tau = angle(tau)
%   QMODE = 'mean': mean flow only
%       Ubar = 12-day running mean of U_plat,           q = 0.5 rho |Ubar|^2 L H
%       angles relative to the mean-flow direction th_Ubar
%   C_D = |Fbar| cos(th_F - th) / q,  C_L = |Fbar| sin(th_F - th) / q
%   (C_L > 0 = force to the LEFT of the flow)
% Running mean is centred, 24 samples (12 d) at every 12-h step; the first and
% last 6 days are dropped. Mask: 2016 onward and |Ubar| > UMIN (default 0.03 m/s,
% as in the 12-day window analysis). Plotted vs the mean-flow direction, coloured by |Ubar|.
%   (a) C_D BT   (b) C_L BT   (c) C_D BC   (d) C_L BC
%   red circles/line : direction-bin median (18 bins)
%   black circle     : C = 0
%   gray line        : Mahe island outline (shape reference, scaled)
%
% Rebuilt from CODE/backup_first/DRAG_LIFT_COEFF.m (move = 6, median binning)
% using only files in this folder:
%   upstream_velocity_no_tide_his.mat (on_plat_u/v, time)
%   drag_calculation.mat              (BT_X/Y, BC_X/Y, time)
%   Mygrid_real.mat                   (island outline)

if ~exist('UMIN', 'var'),  UMIN = 0.03; end       % m/s, threshold on |Ubar|
if ~exist('QMODE', 'var'), QMODE = 'stress'; end   % 'stress' or 'mean'
clearvars -except UMIN QMODE; clc; close all;
dataDir = drag_data_dir();   % set in functions/drag_data_dir.m
if isempty(dataDir), dataDir = pwd; end

%% Load data
VUP  = load(fullfile(dataDir, 'upstream_velocity_no_tide_his.mat'));
DRAG = load(fullfile(dataDir, 'drag_calculation.mat'));
time = VUP.time;
DRAG.BC_X = DRAG.BC_X * 9.81;
DRAG.BC_Y = DRAG.BC_Y * 9.81;

[resort_x, resort_y] = isobath_xy(fullfile(dataDir, 'Mygrid_real.mat'));
[cen_x, cen_y] = centroid(polyshape(resort_x, resort_y));
comp = (resort_x + 1i*resort_y) - (cen_x + 1i*cen_y);

%% Drag / lift coefficients
nw  = 24;                                   % 12 days of 12-h samples
n   = numel(time);  idx = 1:n;
ok  = idx > nw/2 & idx <= n - nw/2;         % drop partial windows at the ends
rm  = @(x) movmean(x, nw);
u   = VUP.on_plat_u + 1i*VUP.on_plat_v;          % 12-h velocity (complex)
Uc  = rm(u);                                     % Ubar
tau = rm(u .* abs(u));                           % <u|u|>  (time-averaged stress / rho)
FBT = rm(DRAG.BT_X + 1i*DRAG.BT_Y);
FBC = rm(DRAG.BC_X + 1i*DRAG.BC_Y);
current_mag = abs(Uc);                           % colour + mask: |Ubar| in both modes
dum = current_mag > UMIN & year(datetime(time, 'ConvertFrom', 'datenum')) > 2015 & ok;
fprintf('12-day running mean: %d of %d steps kept (|Ubar| > %.2f m/s)\n', sum(dum), n, UMIN);

rho = 1025; L = 30000; H = 60;
switch QMODE
    case 'stress'
        current_ang = angle(tau);
        q = 0.5 * abs(tau) * rho * L * H;
        dth = rad2deg(abs(mod(angle(tau) - angle(Uc) + pi, 2*pi) - pi));
        fprintf('QMODE = stress: q from |<u|u|>|.  |<u|u|>| / |Ubar|^2 median %.2f;  |th_tau - th_Ubar| median %.0f deg\n', ...
            median(abs(tau(dum)) ./ abs(Uc(dum)).^2), median(dth(dum)));
    case 'mean'
        current_ang = angle(Uc);
        q = 0.5 * current_mag.^2 * rho * L * H;
        fprintf('QMODE = mean: q from |Ubar|^2\n');
end
[Cd_BT, Cl_BT] = coeffs(FBT, current_ang, q, dum);
[Cd_BC, Cl_BC] = coeffs(FBC, current_ang, q, dum);
move = 6;                                        % r-axis offset (C = 0 drawn at r = move)
if strcmp(QMODE, 'stress'), rt = 0 : 3 : 18; else, rt = 0 : 6 : 30; end   % r ticks -6...12 / -6...24
nm = {'Cd BT','Cl BT','Cd BC','Cl BC'}; CC = {Cd_BT, Cl_BT, Cd_BC, Cl_BC};
for k = 1:4
    fprintf('  %s  median %+.2f  p5 %+.2f  p95 %+.2f  (outside r-axis: %d)\n', nm{k}, ...
        median(CC{k}(dum)), prctile(CC{k}(dum),5), prctile(CC{k}(dum),95), sum(dum & (CC{k} < -move | CC{k} > max(rt) - move)));
end

%% Direction-bin medians (18 bins)
[N, edges, bin] = histcounts(current_ang, 18);
edges_mid = (edges(1:end-1) + edges(2:end)) / 2;
binmean = @(C) arrayfun(@(j) median(C(bin == j & dum)), 1:numel(N));
C   = {Cd_BT, Cl_BT, Cd_BC, Cl_BC};
lbl = {'(a)', '(b)', '(c)', '(d)'};
rowlbl = {'Barotropic', 'Baroclinic'};   % left of each row
collbl = {'C_D', 'C_L'};                 % top of each column

%% Figure
fi = figure(21); clf; fi.Color = 'w';
fi.Units = 'centimeters'; fi.Position = [2 2 26 22];
cmap = speed_cmap();
colormap(cmap(round(end/4)+1:end, :))     % drop the light-yellow first quarter
til = tiledlayout(2,2); til.Padding = "loose"; til.TileSpacing = "tight";
s = 120 * max(rt) / 30;                  % island outline scaled with the r-axis

for k = 1:4
    nexttile
    ddum = dum & C{k} + move > 0;
    polarscatter(current_ang(ddum), C{k}(ddum) + move, 15, current_mag(ddum), ...
        "filled", "MarkerEdgeColor", [1 1 1]*0.5)
    hold on
    bm = binmean(C{k});
    polarplot([edges_mid, edges_mid(1)], [bm, bm(1)] + move, "Color", "r", ...
        "Marker", "o", "LineWidth", 2);
    polarplot(linspace(-pi,pi,100), move*ones(1,100), "Color", "k", "LineWidth", 2);
    polarplot(angle(comp), s*abs(comp), "Color", [1 1 1]*0.3, "LineWidth", 1.5)
    rlim([0 max(rt)]); rticks(rt); rticklabels(num2str(rt' - move));
    ax = gca; ax.Layer = 'top';
    clim([0.05 0.25])
    % panel letter at the top-left
    text(ax, -0.06, 1.04, lbl{k}, 'Units', 'normalized', 'FontSize', 16, ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'left')
    if mod(k,2) == 1        % row label (left column only)
        text(ax, -0.13, 0.5, rowlbl{(k+1)/2}, 'Units', 'normalized', 'FontSize', 18, ...
            'FontWeight', 'bold', 'Rotation', 90, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom')
    end
    if k <= 2               % column label (top row only)
        text(ax, 0.5, 1.09, collbl{k}, 'Units', 'normalized', 'FontSize', 20, ...
            'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom')
    end
end

cb = colorbar; cb.Layout.Tile = 'east';
cb.Title.String = ['|' char(362) '_{plat}| [m/s]'];   % U-bar = 12-day mean      % title on top of the colorbar
fontsize(fi, 'scale', 1.25)

sfx = ''; if strcmp(QMODE, 'stress'), sfx = '_stress'; end
exportgraphics(fi, fullfile(dataDir, ['figure8_cd_cl_12d' sfx '.png']), 'Resolution', 300);

%% ===================== local functions =====================

function [Cd, Cl] = coeffs(F, ThV, q, dum)
% along-flow (drag) and cross-flow (lift) coefficients of force F
    threl = mod(angle(F) - ThV + pi, 2*pi) - pi;   % = angdiff(ThF - ThV)
    Cd = abs(F) .* cos(threl) ./ q;
    Cl = abs(F) .* sin(threl) ./ q;
    Cd(~dum) = NaN; Cl(~dum) = NaN;
end

function [rx, ry] = isobath_xy(gridfile)
% copy of drag_function/isobath_xy.m (Mahe coastline, small islets removed)
    G = load(gridfile); G = G.Mygrid;
    ftmp = figure('Visible', 'off');
    M = contour(G.lon_rho, G.lat_rho, double(G.mask_rho), [1 1]);
    close(ftmp)
    M = M(:, in_rect(M, [55.3519 55.5737], [-4.8389 -4.5429]));
    rm = {[55.3527 55.3783], [-4.6736 -4.6529]; [55.4891 55.5206], [-4.6454 -4.5832];
          [55.3914 55.4140], [-4.6875 -4.6675]; [55.3725 55.3790], [-4.6405 -4.6363];
          [55.4841 55.4864], [-4.7609 -4.7588]};
    for j = 1:size(rm,1)
        M = M(:, ~in_rect(M, rm{j,1}, rm{j,2}));
    end
    [rx, ry] = closest_point_resort(M(1,:), M(2,:), [55.4406 -4.55687]);
    rx = [rx rx(1)]; ry = [ry ry(1)];
end

function in = in_rect(M, xl, yl)
    in = inpolygon(M(1,:), M(2,:), xl([1 2 2 1]), yl([2 2 1 1]));
end

function [rx, ry] = closest_point_resort(x, y, p0)
% nearest-neighbour ordering of points starting from p0
    z = x + 1i*y; n = numel(z);
    rx = NaN(1,n); ry = NaN(1,n); used = false(1,n);
    [~, I] = min(abs(z - (p0(1) + 1i*p0(2))));
    for j = 1:n
        rx(j) = x(I); ry(j) = y(I); used(I) = true;
        d = abs(z - z(I)); d(used) = NaN;
        [~, I] = min(d);
    end
end

function c = speed_cmap()
% cmocean 'speed' if available, otherwise a close yellow-green substitute
    try
        c = cmocean('speed');
    catch
        k = [1.00 0.99 0.80; 0.84 0.73 0.42; 0.53 0.60 0.13; 0.13 0.48 0.22; 0.09 0.14 0.07];
        c = interp1(linspace(0,1,5), k, linspace(0,1,256));
    end
end
