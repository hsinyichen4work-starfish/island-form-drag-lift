clear;clc; close all;
%%
%% figure10_remake: same as backup_first/BC_BT_RATE_PLOT.m, but all input
% data come from ~/Desktop/drag_data instead of /Volumes/hyc006/field_data
% and the SLOMO shared drive. In-wake temp anomaly is now
% inwake_tempano_pm30.mat (+/-30 deg lee region).
data_dir = drag_data_dir();   % set in functions/drag_data_dir.m
cd(data_dir);

inwake = load("inwake_tempano_pm30.mat","temp_ano_on25m","time");
ZETA = load("inwake_zeta.mat");

rho = 1025;
ST = load('temp_profile.mat');
VUP = load('upstream_velocity_no_tide_his.mat');
time = VUP.time;
DRAG = load('drag_calculation.mat');
DRAG.BC_X = DRAG.BC_X * 9.81;
DRAG.BC_Y = DRAG.BC_Y * 9.81;
%%
current_mag = abs(VUP.on_plat_u + 1i * VUP.on_plat_v);
%%
barotrophic = DRAG.BT_X + 1i* DRAG.BT_Y;
baroclinic = DRAG.BC_X + 1i* DRAG.BC_Y;
for t = 1 : size(time,2)
    dum = ~isnan(ST.temp_onplat_avg(:,t));
    pf = polyfit(ST.z_target(dum)',ST.temp_onplat_avg(dum,t),1);   % linear fit (was fit(...,'poly1'))
    onplat_strat(t) = pf(1);
end

for t = 1 : size(time,2)
    dum = ST.z_target <= -10 & ST.z_target >= -20;
    pf = polyfit(ST.z_target(dum)',ST.temp_onplat_avg(dum,t),1);
    therm_strat(t) = pf(1);
end
%%
dtdz_mat = diff(ST.temp_onplat_avg(1:end,:))./mean(diff(ST.z_target(1:end)));

dtdz_mat(1,:) = NaN; dtdz_mat(end,:) = NaN;
[m,i] = max(dtdz_mat(1:end,:)); mid_z = midpoints(ST.z_target(1:end));

for t = 1 : size(time,2)
    MLD(t) = mid_z(i(t));
end

dum =  (max(ST.temp_onplat_avg(3:end-2,:)) - min(ST.temp_onplat_avg(3:end-2,:))) < 2 |MLD < -50 | MLD > -8;
MLD(dum) = NaN;

figure;
tiledlayout(2,1)
ax(1) = nexttile;hold on
plot(time,(max(ST.temp_onplat_avg(3:end-2,:)) - min(ST.temp_onplat_avg(3:end-2,:))))
scatter(time(~dum),(max(ST.temp_onplat_avg(3:end-2,~dum)) - min(ST.temp_onplat_avg(3:end-2,~dum))),3,"red","filled")

ax(2) = nexttile; hold on
pcolor(time,mid_z,dtdz_mat); shading flat
plot(time,MLD,"Color","w","LineStyle","none","Marker",".")

linkaxes(ax,"x")
%% g′ ≈ N² H
if exist("gsw_SA_from_SP","file")
    SA = gsw_SA_from_SP(35, 10, 55.5,-4.5);
else
    SA = 35; % GSW toolbox not on path, use practical salinity
end

dens = sw_dens0(SA*ones(size(ST.temp_onplat_avg)), ST.temp_onplat_avg);
for t = 1 : length(time)
    delta_den_den0(t) = (max(dens(:,t)) - min(dens(:,t))) / mean(dens(:,t));
end
%%
del_tz_1_40 = ST.temp_onplat_avg(ST.z_target==-1,:) - ...
    ST.temp_onplat_avg(ST.z_target==-40,:);
del_tz_10_19 = ST.temp_onplat_avg(ST.z_target==-10,:) - ...
    ST.temp_onplat_avg(ST.z_target==-19,:);
temp_ano_on25m = inwake.temp_ano_on25m;
%%
new_time = inwake.time(1:1:end); new_time(year(new_time) <= 2015) = [];
bt = average_in_new_time(time,barotrophic,new_time);
bc = average_in_new_time(time,baroclinic,new_time);

btmag = average_in_new_time(time,abs(barotrophic),new_time);
bcmag = average_in_new_time(time,abs(baroclinic),new_time);
strat = average_in_new_time(time,onplat_strat,new_time);
strat_therm = average_in_new_time(time,therm_strat,new_time);

reduce_g = average_in_new_time(time,delta_den_den0,new_time) * 9.81;
cur_mag = average_in_new_time(time,current_mag,new_time);

DX = average_in_new_time(inwake.time,temp_ano_on25m,new_time);
DZ = average_in_new_time(time,del_tz_1_40,new_time);

h_ssh = average_in_new_time(ZETA.time,ZETA.region_average_zeta,new_time);

MLD1 = average_in_new_time(time,MLD,new_time);

N = (reduce_g / 50).^(0.5);
Fr = cur_mag ./(N.*50);
%%
window_length = 12;
window_time = new_time(1) - window_length/4 : ...
            window_length/2 : new_time(end) + window_length/4;

for j = 1 : length(window_time)
    t_dum = find(new_time > window_time(j) - window_length/2 & ...
        new_time < window_time(j) + window_length/2);
    bt_wind(j) = mean(btmag(t_dum),"omitmissing");
    bc_wind(j) = mean(bcmag(t_dum),"omitmissing");
    strat_wind(j) = mean(strat(t_dum),"omitmissing");

    therm_st_wind(j) = mean(strat_therm(t_dum),"omitmissing");

    N_wind(j) = mean(N(t_dum),"omitmissing");
    Fr_wind(j) = mean(Fr(t_dum),"omitmissing");
    cur_wind(j) = mean(cur_mag(t_dum),"omitmissing");
    curstd(j) = std(cur_mag(t_dum),"omitmissing");

    DX_wind(j) = mean(DX(t_dum),"omitmissing");
    DZ_wind(j) = mean(DZ(t_dum),"omitmissing");
    h_ssh_wind(j) = mean(h_ssh(t_dum),"omitmissing");

    MLD_wind(j) = mean(MLD1(t_dum),"omitmissing");
end

figure;clf; hold on
plot(window_time,therm_st_wind)
plot(window_time,strat_wind)

figure;clf; hold on
scatter(therm_st_wind,strat_wind)

%%
dum = cur_wind > 0.03;
x = log10(Fr_wind(dum)); y = log10(bc_wind(dum)./bt_wind(dum));
p = polyfit(x, y, 1);   % linear fit
slope = p(1)
r2 = 1 - sum((y - polyval(p, x)).^2) / sum((y - mean(y)).^2)   % R^2 of the linear fit

figure; clf;
ti = tiledlayout(1,2); ti.Padding = "compact"; ti.TileSpacing = "tight";
nexttile; hold on;
colordum = MLD_wind; cl = [-50 -20];
scatter_and_bin2(Fr_wind(dum), bc_wind(dum)./bt_wind(dum), ...
    colordum(dum),20,1);
colorbar; ylim(2.2*[0 1]);
clim(cl)
xscale('log');
yscale('log')

nexttile; hold on;
colordum = DX_wind./strat_wind; cl = [-5 0];
scatter_and_bin2(Fr_wind(dum), bc_wind(dum)./bt_wind(dum), ...
    colordum(dum),20,1);
colorbar; ylim(2.2*[0 1]);
clim(cl)
xscale('log');
yscale('log')

%%
dum = cur_wind > 0.03;
data_keep = length(find(dum))./length(window_time);

figure; clf;colormap(cmocean('balance'))
ti = tiledlayout(1,1); ti.Padding = "compact"; ti.TileSpacing = "tight";
nexttile; hold on;
colordum = MLD_wind - DX_wind./strat_wind; cl = [-50 -0];
[edges] = scatter_and_bin2(Fr_wind(dum), bc_wind(dum)./bt_wind(dum), ...
    colordum(dum),20,1);
colorbar; ylim(2.2*[0 1]);
clim(cl)
xscale('log');
yscale('log')

%%
dum = cur_wind > 0.03;

figure; cmp = colormap("copper");
clf;colormap(flip(cmp))
ti = tiledlayout(1,1); ti.Padding = "compact"; ti.TileSpacing = "tight";
nexttile; hold on;
colordum = cur_wind; cl = [0 0.25];
[edges] = scatter_and_bin2(Fr_wind(dum), bc_wind(dum)./bt_wind(dum), ...
    colordum(dum),20,1);
colorbar; ylim(2.2*[0 1]);
clim(cl)
xscale('log');
yscale('log')

%%
dum = cur_wind > 0.03;

figure; cmp = cmocean('balance');
clf;colormap(cmp)
ti = tiledlayout(1,1); ti.Padding = "compact"; ti.TileSpacing = "tight";
nexttile; hold on;
colordum = DX_wind; cl = 2*[-1 1];
[edges] = scatter_and_bin2(Fr_wind(dum), bc_wind(dum)./bt_wind(dum), ...
    colordum(dum),20,1);
colorbar; ylim(2.2*[-1 1]);
clim(cl)
xscale('log');yscale('log'); axis square

%%
dum = cur_wind > 0.03;

figure; clf;colormap("copper")
ti = tiledlayout(1,1); ti.Padding = "compact"; ti.TileSpacing = "tight";
nexttile; hold on;
colordum = MLD_wind ./ (cur_wind.^2./N_wind); cl = 80*[-1 -0];
[edges] = scatter_and_bin2(Fr_wind(dum), bc_wind(dum)./bt_wind(dum), ...
    colordum(dum),20,1);
colorbar; ylim(2.2*[0 1]);
clim(cl)
xscale('log');
yscale('log')

%% BC/BT vs Fr, colored by Delta_H T / Delta_Z T
dum = cur_wind > 0.03;

figure; clf;colormap(flip(cmocean('dense')))
ti = tiledlayout(1,1); ti.Padding = "compact"; ti.TileSpacing = "tight";
nexttile; hold on;
colordum = DX_wind./DZ_wind; cl = 0.4*[-1 0];
[edges] = scatter_and_bin2(Fr_wind(dum), bc_wind(dum)./bt_wind(dum), ...
    colordum(dum),20,1);
positived = dum &  colordum > 0;
hpos = scatter(Fr_wind(positived), bc_wind(positived)./bt_wind(positived), ...
    [],[0.9882    0.6824    0.8941],"filled")
h = colorbar; ylabel(h, '\Delta_H T / \Delta_Z T');
clim(cl)
xscale('log'); xlabel("Fr")
yscale('log'); ylabel("BC/BT")
add_loglog_slope(0.28, 0.8, [0.25000    0.35000])
legend(hpos,"Positive DT_x/DT_z","Location","southwest")
fontsize("scale",1.2)

%% BC/BT vs Fr, colored by Delta_H T_BT
dum = cur_wind > 0.03;

figure; clf;colormap(flip(cmocean('dense')))
ti = tiledlayout(1,1); ti.Padding = "compact"; ti.TileSpacing = "tight";
nexttile; hold on;
colordum = DX_wind; cl = 1.2*[-1 0];
xdata10 = Fr_wind(dum); ydata10 = bc_wind(dum)./bt_wind(dum);
scatter(xdata10, ydata10, [], colordum(dum), "filled", "MarkerEdgeColor", "k");

% bins of 20 points (as in scatter_and_bin2): mean + 25th/75th percentiles
sortx10 = sort(xdata10);
edges = sortx10(1 : 20 : length(xdata10)); edges(end) = sortx10(end);
[binN10,edges,bin10] = histcounts(xdata10,edges);
clear bindata_mean10 quart_2510 quart_7510
for jj = 1 : length(binN10)
    bindata_mean10(jj) = mean(ydata10(bin10 == jj),"omitmissing");
    quart_2510(jj) = quantile(ydata10(bin10 == jj),0.25);
    quart_7510(jj) = quantile(ydata10(bin10 == jj),0.75);
end
errorbar(midpoints(edges),bindata_mean10, ...
    (bindata_mean10-quart_2510),(quart_7510-bindata_mean10), ...
    "LineStyle","none","Color","r","LineWidth",2)
scatter(midpoints(edges),bindata_mean10,90,"r","s","filled")

positived = dum &  colordum > 0;
hpos = scatter(Fr_wind(positived), bc_wind(positived)./bt_wind(positived), ...
    [],[0.9882    0.6824    0.8941],"filled");
h = colorbar; title(h, '\Delta_X T_{BT} [°C]');
h.Title.Units = "normalized"; h.Title.Position = [1 1.01 0];
h.Title.HorizontalAlignment = "right"; h.Title.VerticalAlignment = "bottom";
clim(cl)
xscale('log'); xlabel("Fr_H")
yscale('log'); ylabel("|F_{BC}|/|F_{BT}|")
add_loglog_slope(0.28, 0.8, [0.25000    0.35000])
text(0.30, 0.85, "-1 slope")

% log-log fit of BC/BT vs Fr (same points as the scatter)
p10 = polyfit(log10(xdata10), log10(ydata10), 1);
xx10 = [min(xdata10) max(xdata10)];
hfit = plot(xx10, 10.^polyval(p10, log10(xx10)), "k", "LineWidth", 0.75);

legend([hpos hfit],["Positive \Delta_X T_{BT}", ...
    "Fit, slope = " + num2str(p10(1),"%.2f")],"Location","southwest")
grid on; box on; axis square
fontsize("scale",1.2)

figure; cl = 1.2*[0 1];
scatter_and_bin2(bc_wind(dum),DX_wind(dum),bc_wind(dum)./bt_wind(dum),20,1);
h = colorbar; ylabel(h, 'BC/BT');
clim(cl); xlabel("|BC|"); ylabel("\Delta_H T")

figure; cl = 0.4*[0 1];
scatter_and_bin2(bc_wind(dum),DX_wind(dum),Fr_wind(dum),20,1);
h = colorbar; ylabel(h, 'Fr');
clim(cl); xlabel("|BC|"); ylabel("\Delta_H T")

colordum = (bc_wind(dum) + bt_wind(dum))/2;
figure; clf;colormap(flip(cmocean('dense')))
scatter_and_bin2(Fr_wind(dum), bc_wind(dum)./bt_wind(dum), ...
    colordum,20,1);
colorbar; clim([0 1]*10^8)
xscale('log'); xlabel("Fr")
yscale('log'); ylabel("BC/BT")

colordum = h_ssh_wind;
figure; clf;colormap(flip(cmocean('dense')))
scatter_and_bin2(Fr_wind(dum), bc_wind(dum)./bt_wind(dum), ...
    colordum(dum),20,1);
positived = dum &  colordum > 0;
scatter(Fr_wind(positived), bc_wind(positived)./bt_wind(positived), ...
    [],[0.9882    0.6824    0.8941],"filled")
xscale('log'); xlabel("Fr")
yscale('log'); ylabel("BC/BT")

%%
figure
scatter_and_bin2(bc_wind(dum)./bt_wind(dum),DX_wind(dum),Fr_wind(dum),20,1);

figure
scatter_and_bin2(bc_wind(dum)./bt_wind(dum),bc_wind(dum),Fr_wind(dum),20,1);

figure
scatter_and_bin2(bc_wind(dum)./bt_wind(dum),bt_wind(dum),Fr_wind(dum),20,1);

figure
scatter_and_bin2(bc_wind(dum),DX_wind(dum),Fr_wind(dum),20,1);

figure
scatter_and_bin2(Fr_wind(dum),bc_wind(dum),DX_wind(dum),20,1);
xscale('log'); yscale('log');

figure
scatter(bc_wind./bt_wind,DX_wind)

figure
scatter(bc_wind./bt_wind,DX_wind./DZ_wind)

%% save every figure as figure_[number].jpg in drag_data/figurefor10
out_dir = fullfile(data_dir,"figurefor10");
if ~exist(out_dir,"dir"); mkdir(out_dir); end
figs = findall(groot,"Type","figure");
for k = 1 : length(figs)
    exportgraphics(figs(k),fullfile(out_dir, ...
        "figure_" + figs(k).Number + ".jpg"),"Resolution",300)
end
