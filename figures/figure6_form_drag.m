%% figure6_form_drag.m
% Regenerates Figure 6: barotropic (F_BT) and baroclinic (F_BC) form drag.
%   (a),(b) stick (quiver) time series of F_BT and F_BC
%   (c),(d) polar scatter of F_BT and F_BC coloured by monsoon season
%
% Self-contained: needs only drag_calculation.mat in the same folder as this
% script (BT_X, BT_Y, BC_X, BC_Y, time [datenum]).
% Based on CODE/backup_first/drag_QUIVER_plot0611.m, with the BC/BT_Y mix-up
% in panel (d) (JJA points) fixed.

clear; clc; close all;
dataDir = drag_data_dir();   % set in functions/drag_data_dir.m
if isempty(dataDir), dataDir = pwd; end

%% Load data
DRAG = load(fullfile(dataDir, 'drag_calculation.mat'));
t    = DRAG.time(:);
FBT  = DRAG.BT_X(:) + 1i*DRAG.BT_Y(:);           % [N]
FBC  = (DRAG.BC_X(:) + 1i*DRAG.BC_Y(:)) * 9.81;  % [N] (same g factor as original)

%% Season masks
dv  = datevec(t);
yr  = dv(:,1);  mo = dv(:,2);
use = yr > 2015;
jja = ismember(mo, [6 7 8]);
djf = ismember(mo, [12 1 2]);
inter = ~jja & ~djf;

% shading bounds (as in the original figure)
yrs = (2015:2018)';
NW_BOUND = [datenum(yrs,12,1), datenum(yrs+1,3,1)];   % Dec-Feb
SE_BOUND = [datenum(yrs, 6,1), datenum(yrs, 9,1)];    % Jun-Aug

% colours
cNWshade = [0.7529 0.3608 0.9843];
cSEshade = [0.2863 0.8588 0.2510];
cInter   = [0.9294 0.6941 0.1255];
cJJA     = [0.2314 0.6667 0.1961];
cDJF     = [0.5216 0.0863 0.8196];
cStick   = [0      0.4470 0.7410];

%% Figure layout
fig = figure(1); clf;
fig.Units = 'centimeters'; fig.Position = [2 2 30 22]; fig.Color = 'w';
til = tiledlayout(7,4); til.Padding = 'compact'; til.TileSpacing = 'tight';

yMax  = 3e8;          % y-limit of stick panels [N]
xlimT = [min(t(use)) max(t(use))];

%% (a) F_BT stick plot
axA = nexttile([2 4]);
stick_plot(axA, t(use), FBT(use), yMax, xlimT, cStick);
shade_seasons(axA, NW_BOUND, SE_BOUND, yMax, cNWshade, cSEshade);
ylabel('[N]'); title('\bfF_{BT}');
text(axA, 0.005, 0.85, '(a)', 'Units','normalized', 'FontWeight','bold');
set(axA, 'XTickLabel', []);

%% (b) F_BC stick plot
axB = nexttile([2 4]);
stick_plot(axB, t(use), FBC(use), yMax, xlimT, cStick);
shade_seasons(axB, NW_BOUND, SE_BOUND, yMax, cNWshade, cSEshade);
ylabel('[N]'); title('\bfF_{BC}');
text(axB, 0.005, 0.85, '(b)', 'Units','normalized', 'FontWeight','bold');
xt = datenum(2016, 3:3:33, 1);           % Mar 2016, Jun 2016, ...
set([axA axB], 'XTick', xt);
set(axB, 'XTickLabel', cellstr(datestr(xt, 'mmm yyyy')));
linkaxes([axA axB], 'x');

%% (c) F_BT polar scatter
nexttile([3 2]);
polar_season(FBT, use, inter, jja, djf, cInter, cJJA, cDJF); axC = gca;   % polar axes
title('\bfF_{BT} [N]');
text(0.02, 1.02, '(c)', 'Units','normalized', 'FontWeight','bold');

%% (d) F_BC polar scatter
nexttile([3 2]);
polar_season(FBC, use, inter, jja, djf, cInter, cJJA, cDJF); axD = gca;
% shared radial limit: (c)'s automatic limit (covers all data), applied to both
rmax = max(axC.RLim(2), axD.RLim(2));
axC.RLim = [0 rmax]; axD.RLim = [0 rmax];
title('\bfF_{BC} [N]');
text(0.02, 1.02, '(d)', 'Units','normalized', 'FontWeight','bold');
lgd = legend('Inter-monsoon', 'JJA (SE monsoon)', 'DJF (NW monsoon)');

fontsize(fig, 'scale', 1.5);

% Legend centred in the gap between (c) and (d), near the bottom
lgd.Units = 'normalized';
lgd.Position(1:2) = [0.5 - lgd.Position(3)/2, 0.03];

% Stick directions depend on the final axes shape -> redraw after layout
drawnow;
stick_plot(axA, t(use), FBT(use), yMax, xlimT, cStick);
stick_plot(axB, t(use), FBC(use), yMax, xlimT, cStick);

%% Save
exportgraphics(fig, fullfile(dataDir, 'figure6_form_drag.png'), 'Resolution', 300);
% exportgraphics(fig, fullfile(dataDir, 'figure6_form_drag.pdf'), 'ContentType', 'vector');

%% ===================== local functions =====================

function stick_plot(ax, t, F, yMax, xl, col)
% Stick plot of complex vector F at times t. Vertical axis is in Newtons;
% the horizontal component is rescaled by the axes' aspect ratio so each
% stick points in its true compass direction (east = right, north = up).
    delete(findobj(ax, 'Tag', 'sticks'));
    hold(ax, 'on');
    xlim(ax, xl); ylim(ax, [-1 1]*yMax);
    oldUnits = ax.Units; ax.Units = 'pixels';
    pos = ax.InnerPosition; ax.Units = oldUnits;
    % data units per pixel in x and y
    dxpp = diff(xl) / pos(3);
    dypp = 2*yMax   / pos(4);
    kx   = dxpp / dypp;                         % days per Newton
    X = [t, t + real(F)*kx, nan(size(t))]';
    Y = [zeros(size(t)), imag(F), nan(size(t))]';
    plot(ax, X(:), Y(:), '-', 'Color', col, 'LineWidth', 0.5, 'Tag', 'sticks');
    yline(ax, 0, 'k-', 'LineWidth', 0.3, 'HandleVisibility','off');
    ax.YTick = (-2:2)*1e8;
    ax.YTickLabel = compose('%.0e', ax.YTick);
    box(ax, 'on');
end

function shade_seasons(ax, NWb, SEb, yMax, cNW, cSE)
    hold(ax, 'on');
    yl = [-1 1]*yMax;
    for j = 1:size(NWb,1)
        patch(ax, NWb(j,[1 2 2 1]), yl([1 1 2 2]), cNW, 'FaceAlpha',0.2, ...
              'EdgeColor','none', 'HandleVisibility','off');
        patch(ax, SEb(j,[1 2 2 1]), yl([1 1 2 2]), cSE, 'FaceAlpha',0.2, ...
              'EdgeColor','none', 'HandleVisibility','off');
    end
    ch = ax.Children;                        % patches to the back
    isP = arrayfun(@(h) isa(h,'matlab.graphics.primitive.Patch'), ch);
    ax.Children = [ch(~isP); ch(isP)];
end

function polar_season(F, use, inter, jja, djf, cI, cJ, cD)
    m = use & inter;
    polarscatter(angle(F(m)), abs(F(m)), 6, cI, 'filled', 'MarkerFaceAlpha', 0.8);
    hold on
    m = use & jja;
    polarscatter(angle(F(m)), abs(F(m)), 6, cJ, 'filled', 'MarkerFaceAlpha', 0.8);
    m = use & djf;
    polarscatter(angle(F(m)), abs(F(m)), 6, cD, 'filled', 'MarkerFaceAlpha', 0.8);
end
