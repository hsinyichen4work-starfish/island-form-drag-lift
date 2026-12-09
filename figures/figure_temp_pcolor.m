% FIGURE_TEMP_PCOLOR  Thermistor temperature anomaly, obs vs model (pcolor).
% Rebuilt from lab/CODE/backup_first/pcolor_new.m using only files in this
% folder. Filter helpers are local (end of file). Added: Mahe map with the
% thermistor positions (coordinates from figure_code/figure_1.m) in the
% bottom-left space.
%   LP  : 9-day Butterworth low-pass (order 4) + CurrFilt pass, minus the
%         instantaneous 9-sensor mean
%   NIO : 3-9 day Butterworth band-pass (obs order 3, model order 4)
clear; clc; close all;
datadir = drag_data_dir();   % set in functions/drag_data_dir.m
if isempty(datadir), datadir = pwd; end
cd(datadir)

%% data
MT = load("therm_loc_model_temp.mat");
model_time = MT.time(:);  model_temp = MT.therm_15_temp;      % time x 9
FT = load("redo_t0_temp.mat");
field_time = FT.time(:);  field_temp = FT.temp';              % time x 9

field_temp = fillmissing2(field_temp, "natural");
field_temp(field_time > 737236, 6:7) = NaN;                   % sensors 6-7 fail after 24 Jul 2018

model_temp_mean = mean(model_temp, 2);
field_temp_mean = mean(field_temp, 2, "omitmissing");

%% filters (as in pcolor_new.m)
dt_m = mean(diff(model_time));  dt_f = mean(diff(field_time));
for j = 1:9
    model_temp_lp(:,j) = butter_lowpass_days(model_temp(:,j), 9, dt_m, 4);
    field_temp_lp(:,j) = butter_lowpass_days(field_temp(:,j), 9, dt_f, 4);
    model_temp_bp(:,j) = butter_bandpass_days(model_temp(:,j), 9, 3, dt_m, 4);
    field_temp_bp(:,j) = butter_bandpass_days(field_temp(:,j), 9, 3, dt_f, 3);
end
ny = 4;
for j = 1:9
    model_temp_9lp(:,j) = CurrFilt(model_temp_lp(:,j)', 9/dt_m, ny, 1);
    field_temp_9lp(:,j) = CurrFilt(field_temp_lp(:,j)', 9/dt_f, ny, 1);
end

%% figure
NIO_PERIOD = [datenum("2017/10/01"), datenum("2017/12/10")];
box_nio = polyshape(NIO_PERIOD([1 1 2 2]), [1 10 10 1]);
cmap = balance_cmap();
T0_x = [55.4669 55.5383 55.5278 55.5357 55.5008 55.4722 55.4616 55.3728 55.4299];
T0_y = [-4.5801 -4.6807 -4.7778 -4.8057 -4.7949 -4.7598 -4.7435 -4.6324 -4.5769];

fi = figure(3); clf; fi.Position = [50 100 1300 800]; fi.Color = 'w';
colormap(cmap); clear ax
ti = tiledlayout(4,2); ti.Padding = "compact"; ti.TileSpacing = "tight";

ax(2) = nexttile([1,2]); hold on;
dum = field_temp_9lp - field_temp_mean;
pcolor(field_time, 1:10, [dum, dum(:,1)]'); shading flat
title("\Delta T_{obs_{LP}}"); xticks([])
plot(box_nio, "FaceAlpha", 0, "EdgeColor", "m", "LineWidth", 2)

ax(1) = nexttile([1,2]); hold on;
dum = model_temp_9lp - model_temp_mean;
pcolor(model_time, 1:10, [dum, dum(:,1)]'); shading flat
title("\Delta T_{mod_{LP}}")
plot(box_nio, "FaceAlpha", 0, "EdgeColor", "m", "LineWidth", 2)

ax(4) = nexttile(6); hold on;
pcolor(field_time, 1:10, [field_temp_bp, field_temp_bp(:,1)]'); shading flat
title("\Delta T_{obs_{NIO}}"); xticks([])

ax(3) = nexttile(8); hold on;
pcolor(model_time, 1:10, [model_temp_bp, model_temp_bp(:,1)]'); shading flat
title("\Delta T_{mod_{NIO}}")

set(ax, 'YDir', 'reverse', 'YTick', 1:2:9, 'Layer', 'top', 'Box', 'on')
ylim(ax, [1 10]); clim(ax, 1.5*[-1 1])
set(ax([3 4]), 'XColor', 'm', 'YColor', 'm', 'LineWidth', 2)   % magenta frame = NIO window
linkaxes(ax([1 2]), "x")
xlim(ax(1), [max([min(field_time) min(model_time)]) min([max(field_time) max(model_time)])])
linkaxes(ax([3 4]), "x"); xlim(ax(3), NIO_PERIOD)
datetick(ax(1), "x", "mmm yyyy", "keeplimits");
datetick(ax(3), "x", "mmm/dd", "keeplimits");
set(ax([3 4]), 'XTickLabelRotation', 30)
% keep axis tick labels black on the magenta-framed axes
for a = ax([3 4]), a.XAxis.TickLabelColor = 'k'; a.YAxis.TickLabelColor = 'k'; a.Title.Color = 'k'; end
cb = colorbar(ax(1)); cb.Layout.Tile = 'east';
% panel labels above the top-left corner: obs LP, mod LP, obs NIO, mod NIO
lbl = ["(a)", "(b)", "(c)", "(d)"]; order = [2 1 4 3];
for k = 1:4
    text(ax(order(k)), 0, 1.02, lbl(k), "Units", "normalized", "FontSize", 14, ...
        "FontWeight", "bold", "VerticalAlignment", "bottom", "HorizontalAlignment", "left")
end

% Mahe map with thermistor positions
axm = nexttile(5, [2,1]); hold on
[cx, cy] = island_outline("Mygrid_real.mat");
fill(cx, cy, 0.85*[1 1 1], 'EdgeColor', 'k', 'LineWidth', 1.5)
scatter(T0_x, T0_y, 70, 'r', 'filled', 'MarkerEdgeColor', 'k')
off = 0.012*[1 1 1 1 1 -1 -1 -1 -1; 0 0 0 0 0 0 0 0 0];       % east sensors right, west sensors left
for k = 1:9
    text(T0_x(k) + off(1,k), T0_y(k), num2str(k), 'FontWeight', 'bold', 'FontSize', 12, ...
        'HorizontalAlignment', ternary(off(1,k) > 0, 'left', 'right'))
end
daspect([1 1 1]); xlim([55.33 55.6]); ylim([-4.84 -4.54])
axis(axm, 'off')                                               % no axes, ticks or box

fontsize(fi, 'scale', 1.3)
exportgraphics(fi, fullfile(datadir, "figure_temp_pcolor.png"), "Resolution", 200)

%% ======================= local functions =======================
function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end

function [x, y] = island_outline(gridfile)
% longest mask=1 contour inside the Mahe box
G = load(gridfile); G = G.Mygrid;
ftmp = figure('Visible', 'off');
C = contour(G.lon_rho, G.lat_rho, double(G.mask_rho), [1 1]);
close(ftmp)
best = 0; k = 1; x = []; y = [];
while k < size(C,2)
    n = C(2,k); xs = C(1,k+1:k+n); ys = C(2,k+1:k+n);
    if mean(xs) > 55.35 && mean(xs) < 55.58 && mean(ys) > -4.84 && mean(ys) < -4.54 && n > best
        best = n; x = xs; y = ys;
    end
    k = k + n + 1;
end
end

function y = butter_lowpass_days(x, t_days, dt_days, order)
% copy of useful_small_tool/butter_lowpass_days.m (NaN-aware, zero phase)
sz = size(x); x = x(:); nan_idx = isnan(x);
if all(nan_idx), y = reshape(x, sz); return, end
ii = (1:numel(x))'; xf = x;
xf(nan_idx) = interp1(ii(~nan_idx), x(~nan_idx), ii(nan_idx), 'linear', 'extrap');
[b, a] = butter(order, (1/t_days) / (1/(2*dt_days)), 'low');
y = filtfilt(b, a, xf); y(nan_idx) = NaN; y = reshape(y, sz);
end

function y = butter_bandpass_days(x, t_low_days, t_high_days, dt_days, order)
% copy of useful_small_tool/butter_bandpass_days.m (NaN-aware, zero phase)
sz = size(x); x = x(:); nan_idx = isnan(x);
if all(nan_idx), y = reshape(x, sz); return, end
ii = (1:numel(x))'; xf = x;
xf(nan_idx) = interp1(ii(~nan_idx), x(~nan_idx), ii(nan_idx), 'linear', 'extrap');
[b, a] = butter(order, [1/t_low_days 1/t_high_days] / (1/(2*dt_days)), 'bandpass');
y = filtfilt(b, a, xf); y(nan_idx) = NaN; y = reshape(y, sz);
end

function Vf = CurrFilt(V, nf, ny, ford)
% copy of check_stable_use/CurrFilt.m (NaNs set to 0 before filtering, restored after)
Vf = V.*NaN; ndum = isnan(V); V(ndum) = 0;
[b, a] = butter(ford, ny/nf);
for i = 1:size(V,1), Vf(i,:) = filtfilt(b, a, V(i,:)); end
Vf(ndum) = NaN;
end

function c = balance_cmap()
% cmocean 'balance' if available, otherwise a close blue-white-red substitute
try
    c = cmocean('balance');
catch
    k = [0.09 0.11 0.26; 0.16 0.38 0.85; 0.95 0.94 0.93; 0.80 0.25 0.16; 0.24 0.05 0.08];
    c = interp1(linspace(0,1,5), k, linspace(0,1,256));
end
end
