clear;clc; close all;
%%
%% figure9_0930: same as figure9_0928.m, but the lee-region temp anomaly
% now comes from the 30 m isobath (iso(3) in isobath_loc_model_temp_multi.mat)
% instead of the 25 m isobath. Two ways of making the anomaly:
%   ano_method = 1 : as in figure9_0928 - window-average the raw column-avg
%                    temp (temp_colavg), then lee-region mean minus
%                    whole-isobath mean
%   ano_method = 2 : lee-region mean minus the UPSTREAM-sector mean (the
%                    +/-30 deg sector facing into the flow, BT angle + 180
%                    deg), i.e. wake water vs water arriving with the
%                    background flow. (temp_colavg_ano in the .mat is only
%                    temp_colavg minus the along-isobath mean, so it would
%                    give exactly the same result as method 1.)
ano_method = 2;
iso_k = 3; % 1 = 15 m, 2 = 25 m, 3 = 30 m isobath
ang_window_deg = 30;

data_dir = drag_data_dir();   % set in functions/drag_data_dir.m
cd(data_dir);

load("isobath25_loc_model_temp.mat","time_all")
multi = load("isobath_loc_model_temp_multi.mat","iso","time");
iso = multi.iso(iso_k);
if ~isequal(multi.time(:), time_all(:))
    warning("time in isobath_loc_model_temp_multi.mat differs from time_all")
end
iso_temp = iso.temp_colavg; % [time x point], full water-column mean
iso_temp_ano = iso.temp_colavg_ano; % [time x point], anomaly already in the .mat (figure 5)
stratdat = load("temp_profile.mat");
load("drag_calculation.mat")
curdat = load("upstream_velocity_no_tide_his.mat");

%% Ekman vs geostrophic current ratio (U_Ek/U_geo), as in
% wind_stress_flux_plot.m, but evaluated on this script's own time_all /
% window grid instead of that script's separate 12-day forward-window one
ssh = load("real_ssh_gradient.mat");
g = 9.81;
geo_u = -(g/ssh.Mygrid.f) .* ssh.grad_y;
geo_v = (g/ssh.Mygrid.f) .* ssh.grad_x;

file = "ERA5_DATA.nc";
valid_time = ncread(file,"valid_time");
u10 = ncread(file,"u10"); v10 = ncread(file,"v10");
wind_u = squeeze(mean(mean(u10,1),2)); wind_v = squeeze(mean(mean(v10,1),2));
time_ref = datenum("1970-01-01","yyyy-mm-dd");
time_era5 = time_ref + double(valid_time)./(60*60*24);
wind_u = average_in_new_time(time_era5,wind_u,time_all);
wind_v = average_in_new_time(time_era5,wind_v,time_all);
raw_wind = wind_u + 1i * wind_v;

[wind_proj,~] = projection_same(real(raw_wind),imag(raw_wind),real(raw_wind),imag(raw_wind));
[~,geo_cur_proj] = projection_same(real(raw_wind),imag(raw_wind),geo_u,geo_v);

rho_a = 1.22; Cd = 1.1*10^-3; wind_exp = 12; rho_water = 1025; H_ek = 20;
tau_wind = rho_a.*Cd.*abs(wind_proj).*-wind_proj;
tau_exp = ExpWeightedWindStress(time_all,tau_wind(:)',wind_exp);
U_ek = (1/(rho_water*abs(ssh.Mygrid.f)*H_ek)) .* tau_exp;

dum = ismember(time,time_all);
BT = BT_X(dum) + 1i * BT_Y(dum);

%%
[resort_x,resort_y] = isobath_xy;
resort_x = [resort_x resort_x(1)];
resort_y = [resort_y resort_y(1)];
[x,y] = centroid(polyshape(resort_x,resort_y));
iso_loc_comp = iso.loc_comp(:).'; % .' not ' (' is the conjugate transpose and flips lat)
isobath_ang = angle(iso_loc_comp - (x + 1i * y));

%%
figure(1); clf
scatter(real(iso_loc_comp),imag(iso_loc_comp),[],isobath_ang,"filled")
colorbar
title(append(num2str(iso.depth)," m isobath angle (sanity check)"))
daspect([1 1 1])

%% stratification over 15-30 m depth (as in figure9_remake.m), using the
% +/- 30 deg temp anomaly
dum = ismember(stratdat.time, time_all);
iso_temp_trim = iso_temp;
iso_temp_ano_trim = iso_temp_ano;
if length(time_all) > length(find(dum))
    moveout = length(time_all) - length(find(dum));
    BT(1:moveout) = [];
    iso_temp_trim(1:moveout,:) = [];
    iso_temp_ano_trim(1:moveout,:) = [];
    geo_cur_proj(1:moveout) = [];
    U_ek(1:moveout) = [];
end

onplat_strat = stratdat.temp_onplat_avg(:,dum);

z_mid = stratdat.z_target' < -15 & stratdat.z_target' > -30;
dens = sw_dens0(35*ones(size(stratdat.temp_onplat_avg)), ...
    stratdat.temp_onplat_avg);
for t = 1 : size(onplat_strat,2)
    zdum = z_mid & ~isnan(onplat_strat(:,t));
    p = polyfit(stratdat.z_target(zdum)',onplat_strat(zdum,t),1);
    dtdz_mid(t) = p(1);
    delta_den_den0(t) = diff(max_min(dens(zdum,t))) / mean(dens(zdum,t));
end

% full-column (0-60 m, all z_target levels) stratification for figures 51
% and 811. Density is taken from onplat_strat (the time-trimmed profiles),
% and N^2 = g * (drho/rho0) / dz uses the real depth span of the levels used
dens_full = sw_dens0(35*ones(size(onplat_strat)), onplat_strat);
for t = 1 : size(onplat_strat,2)
    zdum = ~isnan(onplat_strat(:,t));
    p = polyfit(stratdat.z_target(zdum)',onplat_strat(zdum,t),1);
    dtdz_full(t) = p(1);
    N2_full(t) = 9.81 * diff(max_min(dens_full(zdum,t))) / mean(dens_full(zdum,t)) ...
        / diff(max_min(stratdat.z_target(zdum)));
end

%%
new_time = time_all(year(time_all)>2014)';
window_length = 10;
window_time = new_time(1) - window_length/4 : ...
    window_length/2 : new_time(end) + window_length/4;
vel = abs(curdat.on_plat_u + 1i * curdat.on_plat_v);

for j = 1 : length(window_time)
    t_dum = find(new_time > window_time(j) - window_length/2 & ...
        new_time < window_time(j) + window_length/2);
    BT_wind(j) = mean(abs(BT(t_dum)),"omitmissing");
    BT_ang_wind(j) = angle(mean(BT(t_dum),"omitmissing")); % circular mean via complex avg
    temp_field_wind(j,:) = mean(iso_temp_trim(t_dum,:),1,"omitmissing");
    d_wind = find(abs(angdiff(isobath_ang, BT_ang_wind(j))) < deg2rad(ang_window_deg));
    if ano_method == 1
        ano_afterwind(j) = mean(temp_field_wind(j,d_wind),"omitmissing") - ...
            mean(temp_field_wind(j,:),"omitmissing");
    else
        u_wind = find(abs(angdiff(isobath_ang, BT_ang_wind(j) + pi)) < deg2rad(ang_window_deg));
        ano_afterwind(j) = mean(temp_field_wind(j,d_wind),"omitmissing") - ...
            mean(temp_field_wind(j,u_wind),"omitmissing");
    end
    % window average of the ready-made temp_colavg_ano, lee-region mean (figure 5)
    ano_file_wind(j) = mean(mean(iso_temp_ano_trim(t_dum,d_wind),1,"omitmissing"),"omitmissing");
    temp_std_wind(j) = std(iso_temp_trim(t_dum,:),0,"all","omitmissing");
    dtdz_mid_wind(j) = mean(dtdz_mid(t_dum),"omitmissing");
    dtdz_full_wind(j) = mean(dtdz_full(t_dum),"omitmissing");
    N2_full_wind(j) = mean(N2_full(t_dum),"omitmissing");
    vel_wind(j) = mean(vel(t_dum),"omitmissing");
    vel_wind_std(j) = std(vel(t_dum),"omitmissing");
    reduce_g(j) = mean(delta_den_den0(t_dum),"omitmissing") * 9.81;

    geocur_wind(j) = mean(geo_cur_proj(t_dum),"omitmissing");
    U_ek_wind(j) = mean(U_ek(t_dum),"omitmissing");

    % u/v components separately (as in cd_comp_plot.m), instead of the
    % velocity magnitude only
    umn(j) = mean(curdat.on_plat_u(t_dum),"omitmissing");
    vmn(j) = mean(curdat.on_plat_v(t_dum),"omitmissing");
    % std dev of components first, then calc mag (kept for reference,
    % not used directly in the steadiness ratio below)
    uhpmn(j) = std(curdat.on_plat_u(t_dum),"omitmissing");
    vhpmn(j) = std(curdat.on_plat_v(t_dum),"omitmissing");

    % angle difference between the window-mean BT (tide) vector and the
    % window-mean upstream velocity vector, in degrees
    ang_diff_wind(j) = abs(rad2deg(angdiff(BT_ang_wind(j), angle(umn(j) + 1i * vmn(j)))));
end

% flow steadiness (VR), matching cd_comp_plot.m's definition exactly:
% magnitude of the window-mean velocity VECTOR, divided by the std of
% the speed magnitude (Vstd0 = vel_wind_std here) - NOT mean(|V|)/std(|V|)
Vmn = sqrt(umn.^2 + vmn.^2);
flow_steadiness = Vmn ./ vel_wind_std;

N = (reduce_g / 50).^(0.5);
N_full = sqrt(N2_full_wind); % full 0-60 m column (figures 51, 811)

H = 30;
Fr = vel_wind./(N*H);

ratio_geowind_wind = U_ek_wind ./ geocur_wind;

tag = append(num2str(iso.depth),"m isobath, ano method ",num2str(ano_method),": ");

%% Fr vs flow steadiness, colored by Vmn
% figure(9); clf; hold on; colormap(cmocean('dense'))
% scatter(Fr,flow_steadiness,25,"blue","filled","MarkerEdgeColor",[1 1 1]*0.5)
% grid on; axis square
% box on
% xlabel("Fr = U / (N H)"); ylabel("flow steadiness, mean(vel)/std(vel)")

%% figure 62: same recipe as figure 61 (cooling windows only), but using
% the "average-first" anomaly ano_afterwind instead of temp_ano_wind
dum62 = ano_afterwind < 0;
xdata62 = vel_wind(dum62) ./ N(dum62);
ydata62 = -ano_afterwind(dum62) ./ dtdz_mid_wind(dum62);
sortx62 = sort(xdata62);

edges62 = sortx62(1 : 45 : length(xdata62));
[binN62,edges62,bin62] = histcounts(xdata62,edges62);

clear bindata_median62 quart_2562 quart_7562
for jj = 1 : length(binN62)
    bindata_median62(jj) = median(ydata62(bin62 == jj),"omitmissing");
    quart_2562(jj) = quantile(ydata62(bin62 == jj),0.25);
    quart_7562(jj) = quantile(ydata62(bin62 == jj),0.75);
end

logx62 = log(xdata62(ydata62>0)); logy62 = log(ydata62(ydata62>0));
p62 = polyfit(logx62',logy62',1);
xx62 = [min(xdata62) max(xdata62)];
y_fit62 = polyval(p62, log(xx62));

x_ref62 = xx62;
y062 = exp(y_fit62(1));
y_slope162 = y062 * (x_ref62 / x_ref62(1)).^1;

rsq62 = 1 - sum((logy62 - polyval(p62,logx62)).^2) / sum((logy62 - mean(logy62)).^2);

colordata_steady62 = flow_steadiness(dum62);

figure(62); clf; hold on; colormap(cmocean('dense'))
scatter(xdata62,ydata62,75,colordata_steady62,"filled","MarkerEdgeColor",[1 1 1]*0.5)
errorbar(midpoints(edges62),bindata_median62, ...
    (bindata_median62-quart_2562),(quart_7562-bindata_median62),"LineWidth",2)
c = colorbar; c.Label.String = "flow steadiness, mean(vel)/std(vel)";
grid on; axis square
box on

pp62 = plot(xx62,exp(y_fit62));
pp62.LineWidth = 0.75; pp62.Color = [1 1 1]*0.1;

pl1_62 = plot(x_ref62,y_slope162,"--");
pl1_62.LineWidth = 1; pl1_62.Color = "r";

xlabel("U/N"); ylabel("delta = -ano_{afterwind} / (dT/dz)")
set(gca, 'XScale', 'log')
set(gca, 'YScale', 'log')
title(append(tag,"+/-30 deg, cooling only (ano afterwind), colored by flow steadiness, R^2 = ",num2str(rsq62)))
subtitle(append("fit slope = ",num2str(p62(1))))
clim([0 2])
xlim([5*10^0 10^2])
ylim([5*10^-2 10^2])

%% figure 622: same as figure 62, but a single fixed marker color (no colormap)
% figure(622); clf; hold on
% scatter(xdata62,ydata62,25,[0 0.4470 0.7410],"filled","MarkerEdgeColor",[1 1 1]*0.5)
% errorbar(midpoints(edges62),bindata_median62, ...
%     (bindata_median62-quart_2562),(quart_7562-bindata_median62),"LineWidth",2)
% grid on; axis square
% box on

% pp622 = plot(xx62,exp(y_fit62));
% pp622.LineWidth = 0.75; pp622.Color = [1 1 1]*0.1;

% pl1_622 = plot(x_ref62,y_slope162,"--");
% pl1_622.LineWidth = 1; pl1_622.Color = "r";

% xlabel("U/N"); ylabel("delta = -ano_{afterwind} / (dT/dz)")
% set(gca, 'XScale', 'log')
% set(gca, 'YScale', 'log')
% title(append(tag,"+/-30 deg, cooling only (ano afterwind), R^2 = ",num2str(rsq62)))
% subtitle(append("fit slope = ",num2str(p62(1))))
% xlim([5*10^0 10^2])
% ylim([5*10^-2 10^2])

%% figure 5: same recipe as figure 622, but the anomaly is just the window
% average of iso(iso_k).temp_colavg_ano (from the .mat file) over the
% +/-30 deg lee region, instead of ano_afterwind
dum5 = ano_file_wind < 0;
xdata5 = vel_wind(dum5) ./ N(dum5);
ydata5 = -ano_file_wind(dum5) ./ dtdz_mid_wind(dum5);
sortx5 = sort(xdata5);

edges5 = sortx5(1 : 45 : length(xdata5));
[binN5,edges5,bin5] = histcounts(xdata5,edges5);

clear bindata_median5 quart_255 quart_755
for jj = 1 : length(binN5)
    bindata_median5(jj) = median(ydata5(bin5 == jj),"omitmissing");
    quart_255(jj) = quantile(ydata5(bin5 == jj),0.25);
    quart_755(jj) = quantile(ydata5(bin5 == jj),0.75);
end

logx5 = log(xdata5(ydata5>0)); logy5 = log(ydata5(ydata5>0));
p5 = polyfit(logx5',logy5',1);
xx5 = [min(xdata5) max(xdata5)];
y_fit5 = polyval(p5, log(xx5));
y_slope15 = exp(y_fit5(1)) * (xx5 / xx5(1)).^1;
rsq5 = 1 - sum((logy5 - polyval(p5,logx5)).^2) / sum((logy5 - mean(logy5)).^2);

figure(5); clf; hold on
scatter(xdata5,ydata5,25,[0 0.4470 0.7410],"filled","MarkerEdgeColor",[1 1 1]*0.5)
errorbar(midpoints(edges5),bindata_median5, ...
    (bindata_median5-quart_255),(quart_755-bindata_median5),"LineWidth",2)
grid on; axis square
box on

pp5 = plot(xx5,exp(y_fit5));
pp5.LineWidth = 0.75; pp5.Color = [1 1 1]*0.1;

pl1_5 = plot(xx5,y_slope15,"--");
pl1_5.LineWidth = 1; pl1_5.Color = "r";

xlabel("U/N"); ylabel("delta = -ano_{colavg} / (dT/dz)")
set(gca, 'XScale', 'log')
set(gca, 'YScale', 'log')
title(append(num2str(iso.depth),"m isobath, temp\_colavg\_ano from .mat, +/-30 deg, cooling only, R^2 = ",num2str(rsq5)))
subtitle(append("fit slope = ",num2str(p5(1))))
xlim([5*10^0 10^2])
ylim([5*10^-2 10^2])

%% figure 51: same as figure 5 (window-averaged temp_colavg_ano over the
% +/-30 deg lee region), but N and dT/dz use the full 0-60 m column
% (N_full, dtdz_full_wind) instead of 15-30 m
dum51 = ano_file_wind < 0;
xdata51 = vel_wind(dum51) ./ N_full(dum51);
ydata51 = -ano_file_wind(dum51) ./ dtdz_full_wind(dum51);
sortx51 = sort(xdata51);

edges51 = sortx51(1 : 45 : length(xdata51));
[binN51,edges51,bin51] = histcounts(xdata51,edges51);

clear bindata_median51 bindata_mean51 quart_2551 quart_7551
for jj = 1 : length(binN51)
    bindata_median51(jj) = median(ydata51(bin51 == jj),"omitmissing");
    bindata_mean51(jj) = mean(ydata51(bin51 == jj),"omitmissing");
    quart_2551(jj) = quantile(ydata51(bin51 == jj),0.25);
    quart_7551(jj) = quantile(ydata51(bin51 == jj),0.75);
end

logx51 = log(xdata51(ydata51>0)); logy51 = log(ydata51(ydata51>0));
p51 = polyfit(logx51',logy51',1);
xx51 = [min(xdata51) max(xdata51)];
y_fit51 = polyval(p51, log(xx51));
y_slope151 = exp(y_fit51(1)) * (xx51 / xx51(1)).^1;
rsq51 = 1 - sum((logy51 - polyval(p51,logx51)).^2) / sum((logy51 - mean(logy51)).^2);

figure(51); clf; hold on
scatter(xdata51,ydata51,25,"k","filled")
errorbar(midpoints(edges51),bindata_median51, ...
    (bindata_median51-quart_2551),(quart_7551-bindata_median51), ...
    "LineStyle","none","Color",[0.8500 0.3250 0.0980],"LineWidth",2)
scatter(midpoints(edges51),bindata_mean51,90,"r","s","filled")
grid on; axis square
box on

pp51 = plot(xx51,exp(y_fit51));
pp51.LineWidth = 0.75; pp51.Color = [1 1 1]*0.1;

pl1_51 = plot(xx51,y_slope151,"--");
pl1_51.LineWidth = 1; pl1_51.Color = "r";

xlabel("$|\overline{U_{plat}}|/N$ [m]","Interpreter","latex"); ylabel("\delta = -\Delta_X T_{BT} / (dT/dz)_H [m]")
set(gca, 'FontSize', get(gca,'FontSize')*1.2)
set(gca, 'XScale', 'log')
set(gca, 'YScale', 'log')
xlim([2.8180   31.6058])
ylim([0.0755   34.8014])

%% figure 52: linear version of figure 51 using ALL windows (warm ones too).
% delta = C*U/N is multiplied through by dT/dz, so the y axis is just the
% temperature anomaly and no longer contains the stratification:
%   -DeltaT = C * (U/N) * dT/dz
% N and dT/dz are over the full 0-60 m column, as in figure 51
xdata52 = vel_wind(:) ./ N_full(:) .* dtdz_full_wind(:);
ydata52 = -ano_file_wind(:);
ok52 = isfinite(xdata52) & isfinite(ydata52);
xdata52 = xdata52(ok52); ydata52 = ydata52(ok52);

% best fit (slope + intercept), and fit forced through (0,0).
% Both R^2 are relative to the mean of y, so they can be compared directly
sst52 = sum((ydata52 - mean(ydata52)).^2);
p52 = polyfit(xdata52,ydata52,1);
rsq52 = 1 - sum((ydata52 - polyval(p52,xdata52)).^2) / sst52;
C52 = xdata52 \ ydata52; % least squares without intercept
rsq52_0 = 1 - sum((ydata52 - C52*xdata52).^2) / sst52;

% 8 bins with (nearly) equal number of windows: mean, bars = 25-75% quartiles
nbin52 = 8;
[~,order52] = sort(xdata52);
bin52 = zeros(size(xdata52));
bin52(order52) = ceil((1:length(xdata52))' * nbin52 / length(xdata52));
xbin52 = accumarray(bin52,xdata52,[],@mean);
ybin52 = accumarray(bin52,ydata52,[],@mean);
quart_2552 = accumarray(bin52,ydata52,[],@(v) quantile(v,0.25));
quart_7552 = accumarray(bin52,ydata52,[],@(v) quantile(v,0.75));

fprintf('\n===== figure 52: -DeltaT vs (U/N)dT/dz, all windows (n = %d, %d with -DeltaT < 0) =====\n', ...
    length(ydata52), nnz(ydata52 < 0));
fprintf('best fit:      slope %.3f, intercept %.3f degC, R2 %.3f\n', p52(1), p52(2), rsq52);
fprintf('through (0,0): C = %.3f, R2 %.3f\n', C52, rsq52_0);

figure(52); clf; hold on
scatter(xdata52,ydata52,12,[1 1 1]*0.5,"filled")
xx52 = [0 max(xdata52)];
plot(xx52,polyval(p52,xx52),"k-","LineWidth",1);
errorbar(xbin52,ybin52,ybin52-quart_2552,quart_7552-ybin52,"rs","LineWidth",1, ...
    "MarkerSize",9,"MarkerFaceColor","r");
box on; axis square
xlim([0 1.8]); ylim([-0.6 1.4])
xlabel("(U/N) dT/dz  (^{\circ}C)"); ylabel("-\Delta T  (^{\circ}C)")
set(gca,'FontSize',get(gca,'FontSize')*1.2)

%% figure 8: same as figure 5, but x = (U/N)*(dT/dz) and y = -ano
% (instead of U/N vs -ano/(dT/dz)); anomaly = window-averaged temp_colavg_ano from the .mat
dum8 = ano_file_wind < 0;
xdata8 = vel_wind(dum8) ./ N(dum8) .* dtdz_mid_wind(dum8);
ydata8 = -ano_file_wind(dum8);
sortx8 = sort(xdata8);

edges8 = sortx8(1 : 45 : length(xdata8));
[binN8,edges8,bin8] = histcounts(xdata8,edges8);

clear bindata_median8 quart_258 quart_758
for jj = 1 : length(binN8)
    bindata_median8(jj) = median(ydata8(bin8 == jj),"omitmissing");
    quart_258(jj) = quantile(ydata8(bin8 == jj),0.25);
    quart_758(jj) = quantile(ydata8(bin8 == jj),0.75);
end

ok8 = xdata8 > 0 & ydata8 > 0;
logx8 = log(xdata8(ok8)); logy8 = log(ydata8(ok8));
p8 = polyfit(logx8',logy8',1);
xx8 = [min(xdata8(ok8)) max(xdata8(ok8))];
y_fit8 = polyval(p8, log(xx8));
y_slope18 = exp(y_fit8(1)) * (xx8 / xx8(1)).^1;
rsq8 = 1 - sum((logy8 - polyval(p8,logx8)).^2) / sum((logy8 - mean(logy8)).^2);

% figure(8); clf; hold on
% scatter(xdata8,ydata8,25,[0 0.4470 0.7410],"filled","MarkerEdgeColor",[1 1 1]*0.5)
% errorbar(midpoints(edges8),bindata_median8, ...
%     (bindata_median8-quart_258),(quart_758-bindata_median8),"LineWidth",2)
% grid on; axis square
% box on

% pp8 = plot(xx8,exp(y_fit8));
% pp8.LineWidth = 0.75; pp8.Color = [1 1 1]*0.1;

% pl1_8 = plot(xx8,y_slope18,"--");
% pl1_8.LineWidth = 1; pl1_8.Color = "r";

% xlabel("(U/N) \cdot dT/dz (^oC)"); ylabel("-ano_{colavg} (^oC)")
% set(gca, 'XScale', 'log')
% set(gca, 'YScale', 'log')
% title(append(num2str(iso.depth),"m isobath, temp\_colavg\_ano from .mat, ","+/-30 deg, cooling only, R^2 = ",num2str(rsq8)))
% subtitle(append("fit slope = ",num2str(p8(1))))

%% figure 81: same as figure 622, but x = (U/N)*(dT/dz) and y = -ano
% (instead of U/N vs -ano/(dT/dz)); anomaly = ano_afterwind (set by ano_method)
dum81 = ano_afterwind < 0;
xdata81 = vel_wind(dum81) ./ N(dum81) .* dtdz_mid_wind(dum81);
ydata81 = -ano_afterwind(dum81);
sortx81 = sort(xdata81);

edges81 = sortx81(1 : 45 : length(xdata81));
edges81(end) = max(xdata81); % last bin absorbs the leftover high-x points
[binN81,edges81,bin81] = histcounts(xdata81,edges81);

clear bindata_median81 quart_2581 quart_7581 xmed81
for jj = 1 : length(binN81)
    xmed81(jj) = median(xdata81(bin81 == jj),"omitmissing"); % plot at the bin's median x
    bindata_median81(jj) = median(ydata81(bin81 == jj),"omitmissing");
    quart_2581(jj) = quantile(ydata81(bin81 == jj),0.25);
    quart_7581(jj) = quantile(ydata81(bin81 == jj),0.75);
end

ok81 = xdata81 > 0 & ydata81 > 0;
logx81 = log(xdata81(ok81)); logy81 = log(ydata81(ok81));
p81 = polyfit(logx81',logy81',1);
xx81 = [min(xdata81(ok81)) max(xdata81(ok81))];
y_fit81 = polyval(p81, log(xx81));
y_slope181 = exp(y_fit81(1)) * (xx81 / xx81(1)).^1;
rsq81 = 1 - sum((logy81 - polyval(p81,logx81)).^2) / sum((logy81 - mean(logy81)).^2);

% left: log-log, right: same data on linear axes. Fit and slope-1 lines are
% drawn on a dense x grid so they stay curves on linear axes.
% figure 10 (2x2): top row colored by flow steadiness, bottom row by U_Ek/U_geo
xfine81 = logspace(log10(xx81(1)),log10(xx81(2)),200);
axscale81 = ["log","linear"];

colordata81 = {flow_steadiness(dum81), ratio_geowind_wind(dum81)};
cmap81      = {cmocean('dense'), cmocean('balance')};
clim81      = {[0 2], [-2 2]};
clabel81    = ["flow steadiness, |mean(V)|/std(|V|)", "U_{Ek}/U_{geo}"];
% open (unfilled) markers: steadiness < 1 (top), -1 < U_Ek/U_geo < 1 (bottom)
open81      = {colordata81{1} < 1, abs(colordata81{2}) < 1};

figure(10); clf
for ff = 1 : 2
    for ii = 1 : 2
        ax = subplot(2,2,(ff-1)*2 + ii); hold on; colormap(ax,cmap81{ff})
        op = open81{ff};
        scatter(xdata81(~op),ydata81(~op),50,colordata81{ff}(~op),"filled","MarkerEdgeColor",[1 1 1]*0.5)
        scatter(xdata81(op),ydata81(op),50,colordata81{ff}(op),"LineWidth",1)
        errorbar(xmed81,bindata_median81, ...
            (bindata_median81-quart_2581),(quart_7581-bindata_median81),"LineWidth",2)
        c = colorbar; c.Label.String = clabel81(ff); clim(clim81{ff})
        grid on; axis square
        box on

        pp81 = plot(xfine81,exp(polyval(p81,log(xfine81))));
        pp81.LineWidth = 0.75; pp81.Color = [1 1 1]*0.1;

        pl1_81 = plot(xfine81,y_slope181(1) * (xfine81 / xx81(1)).^1,"--");
        pl1_81.LineWidth = 1; pl1_81.Color = "r";

        xlabel("(U/N) \cdot dT/dz (^oC)"); ylabel("-ano_{afterwind} (^oC)")
        set(gca, 'XScale', axscale81(ii))
        set(gca, 'YScale', axscale81(ii))
        title({append(axscale81(ii)," axes, ",tag,"ano afterwind, +/-30 deg, cooling only"), ...
            append("colored by ",clabel81(ff))})
        subtitle(append("fit slope = ",num2str(p81(1)),", R^2 = ",num2str(rsq81)))
    end
end

%% figures 101 / 102 / 103: same data as one row of figure 10, all black
% (103: same as 101 but markers colored by N instead of black).
% hollow square = steadiness < thr_s, hollow triangle = -thr_r < U_Ek/U_geo < thr_r
% (a point meeting both gets both symbols), filled circle = neither.
% figure 101: thr_s = 1, thr_r = 1;  figure 102 (TEST): thr_s = 1, thr_r = 0.8
thrs101   = [1 1 1];     % steadiness threshold for 101 / 102 / 103
thrr101   = [1 0.8 1];   % |U_Ek/U_geo| threshold for 101 / 102 / 103 (TEST)
fignum101 = [101 102 103];
nbin101   = [15 15 15];  % TEST: filled points per green bin for 101 / 102 / 103 (was 45)
colorN101 = [false false true]; % color markers in 103 instead of black
color103  = "U"; % TEST: "U" (window-mean speed vel_wind) or "N" (same N as the x-axis)
if color103 == "U"
    N81 = vel_wind(dum81); clabel103 = "U (m s^{-1})";
else
    N81 = N(dum81);        clabel103 = "N (s^{-1})";
end

for kk = 1 : 3
    thr_s = thrs101(kk); thr_r = thrr101(kk);
    sq101  = colordata81{1} < thr_s;
    tri101 = abs(colordata81{2}) < thr_r;
    neither101 = ~sq101 & ~tri101;

    % bin median / quartiles using only the filled (neither) points, with
    % their OWN bins: same recipe as figure 81 (every 45th sorted x as an
    % edge) but built from the filled points only
    xf101 = xdata81(neither101); yf101 = ydata81(neither101);
    sortxf101 = sort(xf101);
    edges101 = sortxf101(1 : nbin101(kk) : length(xf101));
    edges101(end) = max(xf101); % last bin absorbs the leftover high-x points
    [binN101,edges101,bin101] = histcounts(xf101,edges101);

    clear bindata_median101 quart_25101 quart_75101 xmed101
    for jj = 1 : length(binN101)
        yb = yf101(bin101 == jj);
        xmed101(jj) = median(xf101(bin101 == jj),"omitmissing"); % plot at the bin's median x
        bindata_median101(jj) = median(yb,"omitmissing");
        quart_25101(jj) = quantile(yb,0.25);
        quart_75101(jj) = quantile(yb,0.75);
    end

    ts = num2str(thr_s); tr = num2str(thr_r);
    figure(fignum101(kk)); clf
    tl101 = tiledlayout(1,2,"TileSpacing","compact");
    for ii = 1 : 2
        nexttile; hold on
        if colorN101(kk)
            colormap(gca,cmocean('dense'))
            cN = N81(neither101); cS = N81(sq101); cT = N81(tri101);
        else
            cN = "k"; cS = "k"; cT = "k";
        end
        scatter(xdata81(neither101),ydata81(neither101),50,cN,"filled","o");
        scatter(xdata81(sq101),ydata81(sq101),50,cS,"s","LineWidth",1);
        scatter(xdata81(tri101),ydata81(tri101),50,cT,"^","LineWidth",1);
        if colorN101(kk); clim([min(N81) max(N81)]); end

        % black proxy markers so the legend shows the shapes, not a color
        h101 = gobjects(1,7);
        h101(1) = plot(NaN,NaN,"ko","MarkerFaceColor","k","MarkerSize",sqrt(50));
        h101(2) = plot(NaN,NaN,"ks","LineWidth",1,"MarkerSize",sqrt(50));
        h101(3) = plot(NaN,NaN,"k^","LineWidth",1,"MarkerSize",sqrt(50));
        h101(4) = errorbar(xmed81,bindata_median81, ...
            (bindata_median81-quart_2581),(quart_7581-bindata_median81), ...
            "LineWidth",2,"Color",[0.4940 0.1840 0.5560], ...
            "Marker","o","MarkerSize",sqrt(75),"MarkerFaceColor",[0.4940 0.1840 0.5560]);
        h101(5) = errorbar(xmed101,bindata_median101, ...
            (bindata_median101-quart_25101),(quart_75101-bindata_median101), ...
            "LineWidth",2,"Color",[0.4660 0.6740 0.1880], ...
            "Marker","o","MarkerSize",sqrt(75),"MarkerFaceColor",[0.4660 0.6740 0.1880]);
        grid on; axis square
        box on

        h101(6) = plot(xfine81,exp(polyval(p81,log(xfine81))), ...
            "LineWidth",1.5,"Color",[1 1 1]*0.5);
        h101(7) = plot(xfine81,y_slope181(1) * (xfine81 / xx81(1)).^1,"--", ...
            "LineWidth",1,"Color","r");

        % points per bin, written in a band above all the data:
        % purple row (all-point bins) below, green row (filled-only bins) above
        ymax101 = max(ydata81);
        if axscale81(ii) == "log"
            yrow101 = ymax101 * [2 4]; ytop101 = ymax101 * 8;
        else
            yrow101 = ymax101 * [1.08 1.16]; ytop101 = ymax101 * 1.24;
        end
        text(xmed81, repmat(yrow101(1),size(xmed81)), string(binN81), ...
            "Color",[0.4940 0.1840 0.5560],"FontSize",8,"FontWeight","bold", ...
            "HorizontalAlignment","center","VerticalAlignment","middle");
        text(xmed101, repmat(yrow101(2),size(xmed101)), string(binN101), ...
            "Color",[0.4660 0.6740 0.1880],"FontSize",8,"FontWeight","bold", ...
            "HorizontalAlignment","center","VerticalAlignment","middle");
        yl101 = ylim; ylim([yl101(1) ytop101]);

        xlabel("(U/N) \cdot dT/dz (^oC)"); ylabel("-ano_{afterwind} (^oC)")
        set(gca, 'XScale', axscale81(ii))
        set(gca, 'YScale', axscale81(ii))
        title({append(axscale81(ii)," axes, ",tag,"ano afterwind, +/-30 deg, cooling only"), ...
            append("thresholds: steadiness ",ts,", |U_{Ek}/U_{geo}| ",tr)})
        subtitle(append("fit slope = ",num2str(p81(1)),", R^2 = ",num2str(rsq81)))
    end

    % one shared legend for both panels, below the whole figure
    lgd101 = legend(h101,["steadiness \geq " + ts + " & |U_{Ek}/U_{geo}| \geq " + tr, ...
        "steadiness < " + ts, "-" + tr + " < U_{Ek}/U_{geo} < " + tr, ...
        "bin median (all)","bin median (filled only, own bins)", ...
        "fit (all), slope = " + num2str(p81(1),3), ...
        "slope 1"],"NumColumns",4);
    lgd101.Layout.Tile = "south";

    if colorN101(kk)
        cb101 = colorbar; cb101.Layout.Tile = "east";
        cb101.Label.String = clabel103;
    end
end

%% figure 811: same as figure 81 (log-log + linear panels), but N and
% dT/dz use the full 0-60 m column (N_full, dtdz_full_wind) instead of 15-30 m
dum811 = ano_afterwind < 0;
xdata811 = vel_wind(dum811) ./ N_full(dum811) .* dtdz_full_wind(dum811);
ydata811 = -ano_afterwind(dum811);
sortx811 = sort(xdata811);

edges811 = sortx811(1 : 45 : length(xdata811));
[binN811,edges811,bin811] = histcounts(xdata811,edges811);

clear bindata_median811 quart_25811 quart_75811
for jj = 1 : length(binN811)
    bindata_median811(jj) = median(ydata811(bin811 == jj),"omitmissing");
    quart_25811(jj) = quantile(ydata811(bin811 == jj),0.25);
    quart_75811(jj) = quantile(ydata811(bin811 == jj),0.75);
end

ok811 = xdata811 > 0 & ydata811 > 0;
logx811 = log(xdata811(ok811)); logy811 = log(ydata811(ok811));
p811 = polyfit(logx811',logy811',1);
xx811 = [min(xdata811(ok811)) max(xdata811(ok811))];
y_fit811 = polyval(p811, log(xx811));
y_slope1811 = exp(y_fit811(1)) * (xx811 / xx811(1)).^1;
rsq811 = 1 - sum((logy811 - polyval(p811,logx811)).^2) / sum((logy811 - mean(logy811)).^2);

xfine811 = logspace(log10(xx811(1)),log10(xx811(2)),200);
axscale811 = ["log","linear"];
figure(811); clf
for ii = 1 : 2
    subplot(1,2,ii); hold on
    scatter(xdata811,ydata811,25,[0 0.4470 0.7410],"filled","MarkerEdgeColor",[1 1 1]*0.5)
    errorbar(midpoints(edges811),bindata_median811, ...
        (bindata_median811-quart_25811),(quart_75811-bindata_median811),"LineWidth",2)
    grid on; axis square
    box on

    pp811 = plot(xfine811,exp(polyval(p811,log(xfine811))));
    pp811.LineWidth = 0.75; pp811.Color = [1 1 1]*0.1;

    pl1_811 = plot(xfine811,y_slope1811(1) * (xfine811 / xx811(1)).^1,"--");
    pl1_811.LineWidth = 1; pl1_811.Color = "r";

    xlabel("(U/N \cdot dT/dz)_{0-60} (^oC)"); ylabel("-ano_{afterwind} (^oC)")
    set(gca, 'XScale', axscale811(ii))
    set(gca, 'YScale', axscale811(ii))
    title(append(axscale811(ii)," axes, ",tag,"ano afterwind, N & dT/dz over 0-60 m, +/-30 deg, cooling only"))
    subtitle(append("fit slope = ",num2str(p811(1)),", R^2 = ",num2str(rsq811)))
end

%% shared-denominator check for figure 62 (x = U/N, y = -ano/G both contain
% the stratification G = dT/dz). Spurious-only slope would be ~2.
U_t = vel_wind(:); G_t = dtdz_mid_wind(:); N_t = N(:); dT_t = ano_afterwind(:);
ok_t = dT_t < 0 & U_t > 0 & G_t > 0 & N_t > 0 & ...
    isfinite(U_t) & isfinite(G_t) & isfinite(N_t) & isfinite(dT_t);
U_t = U_t(ok_t); G_t = G_t(ok_t); N_t = N_t(ok_t); dT_t = -dT_t(ok_t);
fprintf('\n===== shared-denominator test (n = %d windows) =====\n', nnz(ok_t));

% ranges: if U spans much more than N, x is mostly U
fprintf('U range: %.3g - %.3g (factor %.1f, 5-95%%: %.1f)\n', min(U_t), max(U_t), ...
    max(U_t)/min(U_t), prctile(U_t,95)/prctile(U_t,5));
fprintf('G range: %.3g - %.3g (factor %.1f, 5-95%%: %.1f)\n', min(G_t), max(G_t), ...
    max(G_t)/min(G_t), prctile(G_t,95)/prctile(G_t,5));
fprintf('N range: %.3g - %.3g (factor %.1f, 5-95%%: %.1f)\n', min(N_t), max(N_t), ...
    max(N_t)/min(N_t), prctile(N_t,95)/prctile(N_t,5));
fprintf('std of log: U %.2f, N %.2f, G %.2f\n', std(log(U_t)), std(log(N_t)), std(log(G_t)));
pNG = polyfit(log(G_t), log(N_t), 1);
r2c = @(a,b) subsref(corrcoef(a,b), struct('type','()','subs',{{1,2}}));
fprintf('N vs G: N ~ G^%.2f (r = %.2f)\n', pNG(1), r2c(log(G_t), log(N_t)));

% observed fit (same as figure 62, on this subset)
lx_t = log(U_t ./ N_t); ly_t = log(dT_t ./ G_t);
p_obs = polyfit(lx_t, ly_t, 1); R2_obs = r2c(lx_t, ly_t)^2;
fprintf('observed: slope %.2f, R2 %.2f\n', p_obs(1), R2_obs);

% OLS with 95% CI using base MATLAB only (no Statistics Toolbox)
n_t = numel(U_t); tcrit = 1.97; % t_{0.975} for ~230 dof

% Test 1a: log|dT| = a log U + b log G + c   (expect a ~ 1, b ~ 0.5)
X1 = [ones(n_t,1), log(U_t), log(G_t)]; y1 = log(dT_t);
coef1 = X1 \ y1; res1 = y1 - X1*coef1;
se1 = sqrt(diag(sum(res1.^2)/(n_t-3) * inv(X1'*X1)));
R2_1 = 1 - sum(res1.^2)/sum((y1-mean(y1)).^2);
fprintf('\nTest 1a: log|dT| ~ log U + log G  (expect 1, 0.5)\n');
fprintf('  a (U) = %.2f  [%.2f, %.2f]\n', coef1(2), coef1(2)-tcrit*se1(2), coef1(2)+tcrit*se1(2));
fprintf('  b (G) = %.2f  [%.2f, %.2f]\n', coef1(3), coef1(3)-tcrit*se1(3), coef1(3)+tcrit*se1(3));
fprintf('  R2 = %.2f\n', R2_1);

% Test 1b: log|dT| - log G = a log U + b log N + c   (expect 1, -1)
X2 = [ones(n_t,1), log(U_t), log(N_t)]; y2 = log(dT_t) - log(G_t);
coef2 = X2 \ y2; res2 = y2 - X2*coef2;
se2 = sqrt(diag(sum(res2.^2)/(n_t-3) * inv(X2'*X2)));
R2_2 = 1 - sum(res2.^2)/sum((y2-mean(y2)).^2);
fprintf('\nTest 1b: log(|dT|/G) ~ log U + log N  (expect 1, -1)\n');
fprintf('  a (U) = %.2f  [%.2f, %.2f]\n', coef2(2), coef2(2)-tcrit*se2(2), coef2(2)+tcrit*se2(2));
fprintf('  b (N) = %.2f  [%.2f, %.2f]\n', coef2(3), coef2(3)-tcrit*se2(3), coef2(3)+tcrit*se2(3));
fprintf('  R2 = %.2f\n', R2_2);

% Test 2: permutation null - shuffle dT across windows, keep U, N, G
rng(0); nperm = 5000; Rnull = zeros(nperm,1); Snull = Rnull;
for k = 1 : nperm
    ly_s = log(dT_t(randperm(numel(dT_t))) ./ G_t);
    pk = polyfit(lx_t, ly_s, 1);
    Snull(k) = pk(1);
    Rnull(k) = r2c(lx_t, ly_s)^2;
end
fprintf('\nTest 2: permutation null (%d shuffles)\n', nperm);
fprintf('  null R2: median %.3f, 95th pct %.3f, 99th pct %.3f (observed %.2f)\n', ...
    median(Rnull), prctile(Rnull,95), prctile(Rnull,99), R2_obs);
fprintf('  null slope: median %.2f, 2.5-97.5%%: [%.2f, %.2f] (observed %.2f)\n', ...
    median(Snull), prctile(Snull,2.5), prctile(Snull,97.5), p_obs(1));
fprintf('  fraction of shuffles with R2 >= observed: %.4f\n', mean(Rnull >= R2_obs));

% figure(623); clf
% subplot(1,2,1); histogram(Rnull,50); xline(R2_obs,"r","LineWidth",2)
% xlabel("R^2 (shuffled \DeltaT)"); ylabel("count"); title("permutation null R^2")
% subplot(1,2,2); histogram(Snull,50); xline(p_obs(1),"r","LineWidth",2)
% xlabel("slope (shuffled \DeltaT)"); title("permutation null slope")

%% figure 63: same as figure 62, two panels colored by N and by dT/dz
% colordata63 = {N(dum62), dtdz_mid_wind(dum62)};
% clabel63 = ["N (s^{-1})", "dT/dz_{15-30} (^oC/m)"];
% figure(63); clf; colormap(cmocean('dense'))
% for ii = 1 : 2
%     subplot(1,2,ii); hold on
%     scatter(xdata62,ydata62,25,colordata63{ii},"filled","MarkerEdgeColor",[1 1 1]*0.5)
%     errorbar(midpoints(edges62),bindata_median62, ...
%         (bindata_median62-quart_2562),(quart_7562-bindata_median62),"LineWidth",2)
%     c = colorbar; c.Label.String = clabel63(ii);
%     grid on; axis square
%     box on

%     pp63 = plot(xx62,exp(y_fit62));
%     pp63.LineWidth = 0.75; pp63.Color = [1 1 1]*0.1;

%     pl1_63 = plot(x_ref62,y_slope162,"--");
%     pl1_63.LineWidth = 1; pl1_63.Color = "r";

%     xlabel("U/N"); ylabel("delta = -ano_{afterwind} / (dT/dz)")
%     set(gca, 'XScale', 'log')
%     set(gca, 'YScale', 'log')
%     title(append(tag,"colored by ",clabel63(ii)))
%     subtitle(append("fit slope = ",num2str(p62(1)),", R^2 = ",num2str(rsq62)))
%     xlim([5*10^0 10^2])
%     ylim([5*10^-2 10^2])
% end

% figure 7: same recipe as figure 62 (cooling windows only, ano_afterwind),
%but colored by U_Ek/U_geo instead of flow steadiness
colordata_geowind7 = ratio_geowind_wind(dum62);

figure(7); clf; hold on; colormap(cmocean('balance'))
scatter(xdata62,ydata62,75,colordata_geowind7,"filled","MarkerEdgeColor",[1 1 1]*0.5)
errorbar(midpoints(edges62),bindata_median62, ...
    (bindata_median62-quart_2562),(quart_7562-bindata_median62),"LineWidth",2)
c = colorbar; c.Label.String = "U_{Ek}/U_{geo}";
grid on; axis square
box on

pp7 = plot(xx62,exp(y_fit62));
pp7.LineWidth = 0.75; pp7.Color = [1 1 1]*0.1;

pl1_7 = plot(x_ref62,y_slope162,"--");
pl1_7.LineWidth = 1; pl1_7.Color = "r";

xlabel("U/N"); ylabel("delta = -ano_{afterwind} / (dT/dz)")
set(gca, 'XScale', 'log')
set(gca, 'YScale', 'log')
title(append(tag,"+/-30 deg, cooling only (ano afterwind), colored by U_{Ek}/U_{geo}, R^2 = ",num2str(rsq62)))
subtitle(append("fit slope = ",num2str(p62(1))))
clim([-1 1]*2)
xlim([5*10^0 10^2])
ylim([5*10^-2 10^2])


%% figure 91: same as figure 9, but Fr uses the delta from figure 62
% (delta = -ano_afterwind / (dT/dz), cooling windows only) instead of H
% delta = -ano_afterwind ./ dtdz_mid_wind;
% Fr91 = vel_wind(dum62) ./ (N(dum62) .* delta(dum62));

% figure(91); clf; hold on; colormap(cmocean('balance'))
% scatter(Fr91,flow_steadiness(dum62),25,ratio_geowind_wind(dum62),"filled","MarkerEdgeColor",[1 1 1]*0.5)
% c = colorbar; c.Label.String = "U_{Ek}/U_{geo}";
% clim([-1 1]*2); xlim([0 150])
% grid on; axis square
% box on
% xlabel("Fr = U / (N \delta)"); ylabel("flow steadiness, mean(vel)/std(vel)")
% title(tag + "cooling only (ano afterwind), \delta = -ano_{afterwind} / (dT/dz)")
