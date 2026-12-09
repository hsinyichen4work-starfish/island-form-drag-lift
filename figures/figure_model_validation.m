% FIGURE_MODEL_VALIDATION  Model vs observation comparison figure (panels a-g).
% Rebuilt from matlab_tool/MATLABTOOL/drag_function/figure_code/figure_2.m
% (plus the data-prep block commented at the bottom of that file), using only
% the files in this folder. All helper functions are local (end of file).
%
% Differences from figure_2.m:
%   (c) wind = ERA5 10-m wind averaged over 54-57E, 4-6S (original used
%       Shared drives/SLOMO/Data/Proc/wind_20152019.mat)
%   (a) island outline taken directly from Mygrid_real.mat mask contour
clear; clc; close all;
datadir = drag_data_dir();   % set in functions/drag_data_dir.m
if isempty(datadir), datadir = pwd; end
cd(datadir)

c_obs = [0.0667 0.4431 0.7451];  c_mod = [0.8667 0.3294 0];
chain_east = [55.65, -4.67];

%% ---------------- data prep (from the commented block of figure_2.m) ----------------
% ADCP east, depth averaged
A = load("adcpe_vel.mat");
field.time = A.t;  field.mean_u = mean(A.U,1);  field.mean_v = mean(A.V,1);
dt = field.time(2) - field.time(1);
vel_file_time = field.time(1) : dt : field.time(end);
field.mean_u = average_in_new_time(field.time, field.mean_u, vel_file_time);
field.mean_v = average_in_new_time(field.time, field.mean_v, vel_file_time);

% model velocity at the chain location (for ellipses + spectrum)
M = load("chain_loc_model_vel.mat");
model.time = M.time(:)';  model.mean_u = M.loc_u;  model.mean_v = M.loc_v;

% model depth-averaged velocity on the plateau (time series d, e)
UP = load("upstream_velocity_no_tide_his.mat");
vel_time = UP.time;  vel_u = UP.on_plat_u;  vel_v = UP.on_plat_v;

% temperature
MT = load("therm_loc_model_temp.mat");  model_time = MT.time;  model_temp = MT.therm_15_temp;
FT = load("redo_t0_temp.mat");          field_time = FT.time;  field_temp = FT.temp;
field_temp = fillmissing2(field_temp, "natural");
field_temp(6:7, field_time > 737236) = NaN;
model_temp_mean = mean(model_temp, 2);
field_temp_mean = mean(field_temp, "omitmissing");

% ERA5 wind, domain average over 54-57E, 4-6S, daily mean
lon = ncread("ERA5_DATA.nc","longitude"); lat = ncread("ERA5_DATA.nc","latitude");
tw  = double(ncread("ERA5_DATA.nc","valid_time"))/86400 + datenum(1970,1,1);
u10 = ncread("ERA5_DATA.nc","u10");  v10 = ncread("ERA5_DATA.nc","v10");   % lon x lat x time
ix = lon >= 54 & lon <= 57;  iy = lat >= -6 & lat <= -4;
wu = squeeze(mean(u10(ix,iy,:), [1 2], "omitmissing"));
wv = squeeze(mean(v10(ix,iy,:), [1 2], "omitmissing"));
wind_time = floor(min(tw)) : floor(max(tw));
wind_u = average_in_new_time(tw, wu, wind_time);
wind_v = average_in_new_time(tw, wv, wind_time);

% obs and model on a common time axis -> variance ellipses + spectra
time = model.time(model.time > max([field.time(1) model.time(1)]) ...
    & model.time < min([field.time(end) model.time(end)]));
u_field = average_in_new_time(A.t, mean(A.U,1), time);
v_field = average_in_new_time(A.t, mean(A.V,1), time);
u_model = average_in_new_time(model.time, model.mean_u, time);
v_model = average_in_new_time(model.time, model.mean_v, time);
[a_f, b_f, theta_f] = var_ellipse(u_field, v_field);
[a_m, b_m, theta_m] = var_ellipse(u_model, v_model);

%% ---------------- figure ----------------
fi = figure(1); clf; fi.Position = [7 100 1320 679]; fi.Color = 'w';
ti = tiledlayout(10,3); ti.Padding = "compact"; ti.TileSpacing = "tight";

% (a) island + variance ellipses
nexttile([5,1]); hold on; t = linspace(0, 2*pi, 100);
[cx, cy] = island_outline("Mygrid_real.mat");
plot(cx, cy, "Color", "k", "LineWidth", 2)
scatter(chain_east(1), chain_east(2), 90, "black", "filled", "hexagram")
R = [cos(theta_f) -sin(theta_f); sin(theta_f) cos(theta_f)];
e = 0.35 .* R * [a_f*cos(t); b_f*sin(t)];
h1 = plot(e(1,:) + chain_east(1), e(2,:) + chain_east(2), 'Color', c_obs, 'LineWidth', 2);
R = [cos(theta_m) -sin(theta_m); sin(theta_m) cos(theta_m)];
e = 0.35 .* R * [a_m*cos(t); b_m*sin(t)];
h2 = plot(e(1,:) + chain_east(1), e(2,:) + chain_east(2), 'Color', c_mod, 'LineWidth', 2);
daspect([1 1 1]); box on; xlim([55.35 55.7]); ylim([-4.85 -4.55])
panel_label("(a)")

% (b) rotary spectra
nexttile(16, [5,1]); hold on;
u_field = fillmissing(u_field, "linear"); v_field = fillmissing(v_field, "linear");
dts = mean(diff(time)); T_WIND = 70;              % 70-day Welch window (as in figure_2.m)
nseg = round(T_WIND / dts); overlap = round(nseg/6);
[f, S_cw, S_ccw, dof] = rotary_spectrum_welch(detrend(u_field), detrend(v_field), dts, nseg, overlap);
loglog(f, movmean(S_cw,2),  '--', 'Color', c_obs, 'LineWidth', 1.5);   % CW  = dashed
loglog(f, movmean(S_ccw,2), '-',  'Color', c_obs, 'LineWidth', 1.5);   % CCW = solid
[f, S_cw, S_ccw] = rotary_spectrum_welch(detrend(u_model), detrend(v_model), dts, nseg, overlap);
loglog(f, movmean(S_cw,2),  '--', 'Color', c_mod, 'LineWidth', 1.5);
loglog(f, movmean(S_ccw,2), '-',  'Color', c_mod, 'LineWidth', 1.5);
% legend proxies: color = data source, line style = rotation
hs(1) = plot(NaN, NaN, '-',  'Color', 'k', 'LineWidth', 1.5);
hs(2) = plot(NaN, NaN, '--', 'Color', 'k', 'LineWidth', 1.5);
set(gca, 'XScale', 'log', 'YScale', 'log'); ylim([0.0002 0.3651]); yl = ylim;
pgon = polyshape([1/3 1/3 1/9 1/9], [yl(1) yl(2) yl(2) yl(1)]);
hp = plot(pgon, "FaceColor", [1 0.9098 0.3922], "FaceAlpha", 0.15); uistack(hp, 'bottom')
line((1/6)*[1 1], yl, 'LineStyle', '--', 'Color', 'k')
% 95% confidence bar
alpha = 0.05; x_ci = 0.5; y_ref = 0.1;
chi2q = @(p, nu) 2*gammaincinv(p, nu/2);          % = chi2inv, no Stats Toolbox needed
y_lo = y_ref * dof / chi2q(1-alpha/2, dof); y_hi = y_ref * dof / chi2q(alpha/2, dof);
dx = 0.02 * x_ci;
plot([x_ci x_ci], [y_lo y_hi], 'k', 'LineWidth', 2);
plot([x_ci-dx x_ci+dx], [y_lo y_lo], 'k', [x_ci-dx x_ci+dx], [y_hi y_hi], 'k', 'LineWidth', 2);
plot(x_ci, y_ref, 'ko', 'MarkerFaceColor', 'k');
text(x_ci*1.12, y_ref, "95%", "FontSize", 12)
% "3-9 days period" arrow
ya = 0.17; plot([1/9 1/3], [ya ya], 'k', 'LineWidth', 1.5);
plot(1/9, ya, 'k<', 1/3, ya, 'k>', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
text(sqrt(1/27), ya*1.45, "3-9 days", "HorizontalAlignment", "center", "FontSize", 12)
text(sqrt(1/27), ya*0.7,  "period",   "HorizontalAlignment", "center", "FontSize", 12)
ylim(yl); xlim([0.01 1])
xlabel('Frequency (cpd)'); ylabel('Spectral density [m^2 s^{-2} cpd^{-1}]');
legend(hs, 'CCW', 'CW', "Location", "southwest");
grid on; box on
panel_label("(b)")

% (c)-(g) time series
xlims = [736330 737303];
ax(1) = nexttile([2,2]); hold off
iw = find(wind_time >= xlims(1) & wind_time <= xlims(2)); iw = iw(1:2:end);  % plotted window, every 2nd day
quiver_time_plot(wind_time(iw), wind_u(iw), wind_v(iw), 5, 5, 0, false);
yl = ylim; hold on; monsoon_shade(yl); ylim(yl); grid on; xticklabels(""); box on
panel_label("(c)")

ax(2) = nexttile([2,2]); hold on
plot(vel_file_time, field.mean_u, 'Color', c_obs);
plot(vel_time, vel_u, 'Color', c_mod, "LineWidth", 1);
yl = [-0.5 0.5]; monsoon_shade(yl); line(xlims, [0 0], "Color", 'k')
ylim(yl); grid on; xticklabels(""); box on; ylabel("[m/s]")
panel_label("(d)")

ax(3) = nexttile([2,2]); hold on
plot(vel_file_time, field.mean_v, 'Color', c_obs);
plot(vel_time, vel_v, 'Color', c_mod, "LineWidth", 1);
yl = [-1 1]; monsoon_shade(yl); line(xlims, [0 0], "Color", 'k')
ylim(yl); grid on; xticklabels(""); box on; ylabel("[m/s]")
panel_label("(e)")

ax(4) = nexttile([2,2]); hold on
plot(field_time, field_temp_mean, 'Color', c_obs);
plot(model_time, model_temp_mean, 'Color', c_mod, 'LineWidth', 1)
yl = [24 32]; monsoon_shade(yl); ylim(yl); grid on; xticklabels(""); box on; ylabel("[°C]")
panel_label("(f)")

eastdum = 1:4; westdum = 5:9;
ax(5) = nexttile([2,2]); hold on
ho = plot(field_time, mean(field_temp(eastdum,:)) - mean(field_temp(westdum,:)), 'Color', c_obs);
hm = plot(model_time, mean(model_temp(:,eastdum),2) - mean(model_temp(:,westdum),2), 'Color', c_mod, 'LineWidth', 1);
yl = 3*[-1 1]; [pn, ps] = monsoon_shade(yl); line(xlims, [0 0], "Color", 'k')
ylim(yl); grid on; box on; ylabel("[°C]")
panel_label("(g)")
legend([ho hm pn ps], "observation", "model", "NW monsoon", "SE monsoon", ...
    "Location", "southoutside", "Orientation", "horizontal")

linkaxes(ax, "x"); xlim(ax(5), xlims)
datetick(ax(5), "x", "mmm yyyy", "keeplimits");
xt = ax(5).XTick; set(ax(1:4), 'XTick', xt)
fontsize(fi, 'scale', 1.2)

exportgraphics(fi, fullfile(datadir, "figure_model_validation.png"), "Resolution", 200)
%% ======================= local functions =======================
function [pn, ps] = monsoon_shade(yl)
% purple = NW monsoon (DJF), green = SE monsoon (JJA), dark lines at 1 Jan 2017/2018
NW = datenum({'2015/12/01','2016/12/01','2017/12/01','2018/12/01'}) + [0 0];
NW(:,2) = datenum({'2016/03/01','2017/03/01','2018/03/01','2019/03/01'});
SE = datenum({'2015/06/01','2016/06/01','2017/06/01','2018/06/01'}) + [0 0];
SE(:,2) = datenum({'2015/09/01','2016/09/01','2017/09/01','2018/09/01'});
hold on
for j = 1:4
    pn = plot(polyshape(NW(j,[1 2 2 1]), yl([1 1 2 2])), "FaceColor", [0.7529 0.3608 0.9843], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    ps = plot(polyshape(SE(j,[1 2 2 1]), yl([1 1 2 2])), "FaceColor", [0.2863 0.8588 0.2510], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
end
line(datenum('2017/01/01')*[1 1], yl, "Color", 0.3*[1 1 1], "LineWidth", 2)
line(datenum('2018/01/01')*[1 1], yl, "Color", 0.3*[1 1 1], "LineWidth", 2)
uistack(findobj(gca, 'Type', 'polygon'), 'bottom')   % shading behind the data lines
end

function panel_label(s)
text(0.01, 0.97, s, "Units", "normalized", "FontSize", 14, "VerticalAlignment", "top")
end

function [a, b, theta] = var_ellipse(u, v)
% principal-axis standard-deviation ellipse
up = u - mean(u, "omitmissing"); vp = v - mean(v, "omitmissing");
ok = ~isnan(up.*vp);
[V, D] = eig(cov(up(ok), vp(ok)));
[lam, idx] = sort(diag(D), 'descend'); V = V(:, idx);
a = sqrt(lam(1)); b = sqrt(lam(2)); theta = atan2(V(2,1), V(1,1));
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

function out = average_in_new_time(old_time, var, new_time)
% bin-average var(old_time) into bins centred on new_time (edges at midpoints)
old_time = old_time(:); var = var(:); new_time = new_time(:);
edges = [new_time(1); (new_time(1:end-1) + new_time(2:end))/2; new_time(end)];
idx = discretize(old_time, edges);
ok = ~isnan(idx) & ~isnan(var);
out = accumarray(idx(ok), var(ok), [numel(new_time) 1], @mean, NaN)';
end

function [f, S_cw, S_ccw, dof] = rotary_spectrum_welch(u, v, dt, nseg, noverlap)
% copy of MATLABTOOL/drag_function/rotary_spectrum_welch.m
u = u(:); v = v(:); good = isfinite(u) & isfinite(v); u = u(good); v = v(good);
N = length(u); fs = 1/dt; step = nseg - noverlap;
nblocks = floor((N - noverlap) / step);
w = hann(nseg); U = sum(w.^2) / nseg;
f_full = (-floor(nseg/2):ceil(nseg/2)-1)' * (fs/nseg);
pos = f_full > 0; neg = f_full < 0; nfreq = min(sum(pos), sum(neg));
f = f_full(pos); f = f(1:nfreq);
Sccw_sum = zeros(nfreq,1); Scw_sum = zeros(nfreq,1);
for k = 1:nblocks
    i1 = (k-1)*step + 1; i2 = i1 + nseg - 1;
    z = detrend(u(i1:i2)).*w + 1i*detrend(v(i1:i2)).*w;
    Sz = abs(fftshift(fft(z))).^2 / (nseg * fs * U);
    Sccw = Sz(pos); Scw = flipud(Sz(neg));
    Sccw_sum = Sccw_sum + Sccw(1:nfreq); Scw_sum = Scw_sum + Scw(1:nfreq);
end
S_ccw = Sccw_sum / nblocks; S_cw = Scw_sum / nblocks; dof = 2 * nblocks;
end

function quiver_time_plot(time, u, v, scale, ref_u, ref_v, noref)
% copy of phd_island_wake/.../plot/quiver_time_plot.m
ref_mag = round(abs(ref_u + 1i*ref_v), 2);
quiver(time, zeros(1, length(time)), scale*u(:)', scale*v(:)', 'off', 'ShowArrowHead', 'off');
hold on; daspect([1 1 1]);
xl = [time(1) time(end)]; yl = ylim; ylim(max(abs(yl))*[-1 1]); yl = ylim;
if ~noref
    x_ref = xl(1) + 0.05*(xl(2)-xl(1)); y_ref = yl(1) + 0.85*(yl(2)-yl(1));
    quiver(x_ref, y_ref, scale*ref_u, scale*ref_v, 'off', 'Color', 'k', 'LineWidth', 1.2);
    text(x_ref, yl(2) + 0.12*(yl(2)-yl(1)), [num2str(ref_mag) ' m/s'], 'Color', 'k', 'FontSize', 12);
end
line(xl, [0 0], 'Color', 'k');
xlim(xl); yticks([]); box on; hold off
end
