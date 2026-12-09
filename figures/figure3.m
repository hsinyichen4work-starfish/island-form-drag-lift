%% figure3.m
% Seasonal (SE vs NW monsoon) upper-ocean temperature anomaly, wind rose,
% and current rose. Reproduces paper Figure 3 (formerly Figure 5).
%   (a) Delta_x T : 0-20 m depth-averaged model temp anomaly (relative to
%       the box mean) + mean flow arrows + thermistor (T0) anomaly dots
%   (b) ERA5 10-m wind rose, bars colored by mean speed in each bin
%   (c) upstream (on-plateau) current rose, colored by mean speed
% SE monsoon = JJA, NW monsoon = DJF; year 2015 excluded.
% Based on mon_avg_replot.m. Output: figure3.png in this folder.

clear; clc; close all;
%%
datadir = drag_data_dir();   % set in functions/drag_data_dir.m
cd(datadir);

%% ---------------- load data ----------------
load("monthly_avg","mthavg")
mth_time = repmat(1:1:12,1,4);  mth_time(end) = [];
mth_year = repelem(2015:2018,12); mth_year(end) = [];   % Jan 2015 - Nov 2018
load("Mygrid_real")

file = "ERA5_DATA.nc";
valid_time = ncread(file,"valid_time");
u10 = ncread(file,"u10"); v10 = ncread(file,"v10");
time_era5 = datenum("1970-01-01","yyyy-mm-dd") + double(valid_time)./86400;
wind_u = squeeze(mean(u10,[1,2])); wind_v = squeeze(mean(v10,[1,2]));
month_wind = month(time_era5); year_wind = year(time_era5);

tmp = load("redo_t0_temp.mat");
current = load('upstream_velocity_no_tide_his.mat');
month_current = month(current.time); year_current = year(current.time);

T0_x = [55.4669 55.5383 55.5278 55.5357 55.5008 55.4722 55.4616 55.3728 55.4299];
T0_y = [-4.5801 -4.6807 -4.7778 -4.8057 -4.7949 -4.7598 -4.7435 -4.6324 -4.5769];

%% ---------------- season masks (exclude 2015) ----------------
isJJA = @(m) (m == 6) | (m == 7) | (m == 8);
isDJF = @(m) (m == 12) | (m == 1) | (m == 2);

season(1).name  = "SE monsoon"; season(1).color = [0.45 0.70 0.25];
season(1).mdl   = isJJA(mth_time)      & (mth_year ~= 2015);
season(1).wind  = isJJA(month_wind)    & (year_wind ~= 2015);
season(1).cur   = isJJA(month_current) & (year_current ~= 2015);
season(1).t0    = isJJA(month(tmp.time));

season(2).name  = "NW monsoon"; season(2).color = [0.55 0.20 0.60];
season(2).mdl   = isDJF(mth_time)      & (mth_year ~= 2015);
season(2).wind  = isDJF(month_wind)    & (year_wind ~= 2015);
season(2).cur   = isDJF(month_current) & (year_current ~= 2015);
season(2).t0    = isDJF(month(tmp.time));

recdum = in_rectangular(Mygrid.lon_rho,Mygrid.lat_rho, ...
    [55.0923 55.9218],[-4.9421 -4.3692]);

%% ---------------- compute seasonal fields ----------------
for s = 1:2
    dum  = season(s).mdl;
    u    = mean(mthavg.u(:,:,:,dum),4);
    v    = mean(mthavg.v(:,:,:,dum),4);
    temp = mean(mthavg.temp(:,:,:,dum),4);
    u_upper    = depth_average_between(Mygrid,u,[0 -20]);
    v_upper    = depth_average_between(Mygrid,v,[0 -20]);
    temp_upper = depth_average_between(Mygrid,temp,[0 -20]);
    [season(s).u_plot,season(s).v_plot,season(s).qlon,season(s).qlat] = ...
        vel_plot_make(Mygrid,round(size(Mygrid.lon_rho,1)/4), ...
        round(size(Mygrid.lat_rho,1)/4),size(u_upper,3),u_upper,v_upper);
    season(s).temp_ano = temp_upper - mean(temp_upper(recdum),"omitmissing");

    t0 = mean(tmp.temp(:,season(s).t0),2,"omitmissing");
    season(s).t0_ano = t0 - mean(t0,"omitmissing");
end
clear mthavg   % free memory (large)

%% ---------------- plot ----------------
balance = cmocean('balance'); speed = cmocean('speed');
x1 = 55.2; x2 = 55.85; y1 = -4.95; y2 = -4.45;
cl_temp = 0.8*[-1 1];  cl_wind = [3 7];  cl_cur = [0.05 0.25];
edges = -pi : pi/18 : pi;
fs = 11;

fi = figure('Color','w','Units','pixels','Position',[50 50 1000 520]);

% normalized layout [left bottom width height]
rowY  = [0.505 0.045];  rowH = 0.40;           % top row = SE, bottom = NW
polInset = 0.035; polH = rowH - 2*polInset;   % shrink polar plots so rows do not collide
mapX  = 0.065; mapW = 0.235;
windX = 0.375; polW = 0.215;
curX  = 0.705;
cbW   = 0.012; cbY = rowY(2) + 0.02; cbH = rowY(1) + rowH - cbY - 0.02;
cbX   = [mapX+mapW+0.012, windX+polW+0.030, curX+polW+0.030];

panel = ["a","b","c"];
for s = 1:2
    % ---- (a) temperature anomaly map ----
    axm(s) = axes('Position',[mapX rowY(s) mapW rowH]);
    top_view_plot(Mygrid,season(s).temp_ano,season(s).u_plot,season(s).v_plot, ...
        season(s).qlon,season(s).qlat,0.4,[x1 x2],[y1 y2],cl_temp,0)
    plot_island_isobath(Mygrid,1*[1 1]);
    set(findobj(axm(s),'Type','contour'),'EdgeColor',[1 1 1]*0.45); % gray island edge
    hold on
    scatter(T0_x,T0_y,45,season(s).t0_ano,"filled", ...
        "MarkerEdgeColor","k","LineWidth",1.2);
    colormap(axm(s),balance); clim(cl_temp);
    set(axm(s),'FontSize',fs-1,'Layer','top','Box','on', ...
        'XTick',55.2:0.1:55.8,'YTick',-4.9:0.1:-4.5,'XTickLabelRotation',0);
    text(axm(s),0.0,1.02,"("+panel(1)+"-"+s+")",'Units','normalized', ...
        'FontSize',fs,'VerticalAlignment','bottom','Clipping','off');

    % ---- (b) wind rose ----
    axw(s) = polaraxes('Position',[windX rowY(s)+polInset polW polH]);
    axes(axw(s));
    wind_current_rose_color(wind_u(season(s).wind),wind_v(season(s).wind),edges, ...
        abs(wind_u(season(s).wind) + 1i*wind_v(season(s).wind)),cl_wind,speed)
    axw(s) = gca;

    % ---- (c) current rose ----
    axc(s) = polaraxes('Position',[curX rowY(s)+polInset polW polH]);
    axes(axc(s));
    wind_current_rose_color(current.on_plat_u(season(s).cur),current.on_plat_v(season(s).cur),edges, ...
        abs(current.on_plat_u(season(s).cur) + 1i*current.on_plat_v(season(s).cur)),cl_cur,speed)
    axc(s) = gca;
end

% polar styling + shared radial limits between seasons
set(findobj(fi,'Type','histogram'),'FaceAlpha',1,'EdgeColor','k','LineWidth',0.4)
rmax_w = max([axw.RLim]); rmax_c = max([axc.RLim]);
set(axw,'RLim',[0 rmax_w],'RTick',100:100:rmax_w);
set(axc,'RLim',[0 rmax_c],'RTick',10:10:rmax_c);
set([axw axc],'FontSize',fs-1,'ThetaTick',0:30:330,'RAxisLocation',90, ...
    'GridColor',[0.7 0.7 0.7],'GridAlpha',0.6);
colormap(axw(1),speed); colormap(axw(2),speed); clim(axw(1),cl_wind); clim(axw(2),cl_wind);
colormap(axc(1),speed); colormap(axc(2),speed); clim(axc(1),cl_cur);  clim(axc(2),cl_cur);
for s = 1:2
    text(axw(s),0.0,1.08,"("+panel(2)+"-"+s+")",'Units','normalized','FontSize',fs);
    text(axc(s),0.0,1.08,"("+panel(3)+"-"+s+")",'Units','normalized','FontSize',fs);
end

% colorbars spanning both rows, unit label on top
cbAx    = [axm(1) axw(1) axc(1)];
cbUnits = ["[" + char(176) + "C]", "[m/s]", "[m/s]"];
for k = 1:3
    cb = colorbar(cbAx(k));
    cb.Position = [cbX(k) cbY cbW cbH];
    cb.FontSize = fs-1;
    cb.Box = 'on';
    annotation(fi,'textbox',[cbX(k)-0.02 cbY+cbH+0.003 0.06 0.04], ...
        'String',cbUnits(k),'EdgeColor','none','FontSize',fs, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom');
end
% colorbar creation can shift axes; re-pin positions
for s = 1:2
    axm(s).Position = [mapX rowY(s) mapW rowH];
    axw(s).Position = [windX rowY(s)+polInset polW polH];
    axc(s).Position = [curX  rowY(s)+polInset polW polH];
end

% column titles
colT = ["\Delta_x T","wind","current"];
colX = [mapX+mapW/2, windX+polW/2, curX+polW/2];
for k = 1:3
    annotation(fi,'textbox',[colX(k)-0.08 0.945 0.16 0.05],'String',colT(k), ...
        'EdgeColor','none','FontSize',fs+2,'HorizontalAlignment','center', ...
        'VerticalAlignment','middle','Interpreter','tex');
end

% row labels (rotated)
for s = 1:2
    text(axm(s),-0.25,0.5,season(s).name,'Units','normalized','Rotation',90, ...
        'HorizontalAlignment','center','FontSize',fs+2,'FontWeight','bold', ...
        'Color',season(s).color);
end

%% ---------------- save ----------------
exportgraphics(fi,fullfile(datadir,"figure3.png"),'Resolution',300);
