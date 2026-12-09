%% figure5.m
% Seasonal bottom-pressure anomaly and form drag on the Mahe plateau.
%   (a) SE monsoon (JJA)   (b) NW monsoon (DJF)
%   shading : p'_bot = g*int(rho') dz + g*rho_back*zeta'  [Pa], inside 33 m isobath
%   arrows  : 0-15 m mean current (black); F_BT (blue), F_BC (purple),
%             F_BT+F_BC (green) drawn from the island centre
% Pipeline from CODE/backup_first/drag_month_avg_plot.m (+ get_drag.m,
% drag_show_plot2.m). Spin-up removed: Jan-Nov 2015 excluded.
%
% Needs in this folder: monthly_avg.mat, monthly_avg_rho_and_zeta.mat,
% Mygrid_real.mat. First run computes the seasonal fields and caches them
% in figure5_data.mat; later runs only re-plot. Delete the cache to recompute.
% Output: figure5.png

clear; clc; close all;
datadir = drag_data_dir();   % set in functions/drag_data_dir.m
cd(datadir);
cachefile = fullfile(datadir,"figure5_data.mat");

%% ---------------- compute (or load cached) seasonal fields ----------------
if isfile(cachefile)
    load(cachefile,"S","Mygrid","region")
else
    load("Mygrid_real","Mygrid")
    m1 = load("monthly_avg","mthavg");
    m2 = load("monthly_avg_rho_and_zeta","mthavg");
    mth_time  = repmat(1:12,1,4);      mth_time(end)  = [];   % Jan 2015 - Nov 2018
    year_time = repelem(2015:2018,12); year_time(end) = [];

    keep = ~(year_time == 2015 & mth_time < 12);              % drop spin-up
    sea  = {ismember(mth_time,[6 7 8]) & keep, ...            % JJA (SE)
            ismember(mth_time,[12 1 2]) & keep};              % DJF (NW)

    % drag region: inside the 33 m isobath around Mahe
    fh = figure('Visible','off');
    ISO = isobath_choose(Mygrid,33,1); close(fh);
    region = inpolygon2d(Mygrid.lon_rho,Mygrid.lat_rho, ...
        ISO.isobath{1}(1,:),ISO.isobath{1}(2,:));
    region = region & logical(Mygrid.mask_rho);

    dep_z = -33:0.1:-1;
    for s = 1:2
        rho  = mean(m2.mthavg.rho(:,:,:,sea{s}),4,'omitmissing');
        zeta = mean(m2.mthavg.zeta(:,:,sea{s}),3,'omitmissing');
        u    = mean(m1.mthavg.u(:,:,:,sea{s}),4,'omitmissing');
        v    = mean(m1.mthavg.v(:,:,:,sea{s}),4,'omitmissing');
        [S(s).BT_X,S(s).BT_Y,S(s).BC_X,S(s).BC_Y,S(s).P] = ...
            get_drag(Mygrid,rho,zeta,region,dep_z);
        S(s).u_upper = upperlayer_calculation(Mygrid,u,-15);
        S(s).v_upper = upperlayer_calculation(Mygrid,v,-15);
    end
    clear m1 m2
    save(cachefile,"S","Mygrid","region","-v7.3")
end

%% ---------------- plot ----------------
balance = cmocean('balance');
xl = [55.2 55.85]; yl = [-4.95 -4.45];    % same domain as figure3
center = [55.4857 -4.68312];      % island centre (arrow origin)
sF  = 3.5e-9;                     % force arrow scale [deg per N]
sV  = 0.2;                        % current arrow scale [deg per m/s] (field and legend)
Fref = 2e7; Vref = 0.5;           % legend reference magnitudes
cBT = [0.00 0.20 0.95]; cBC = [0.55 0.00 0.00]; cSUM = [0.15 0.15 0.15];  % blue, dark red, near-black gray
cIsl = 0.4*[1 1 1];
fs = 11;
panel = ["(a)","(b)"];

% cells inside the 33 m isobath (incl. land) -> gray wherever p'_bot is missing
fh = figure('Visible','off');
ISO = isobath_choose(Mygrid,33,1); close(fh);
insideIso = inpolygon2d(Mygrid.lon_rho,Mygrid.lat_rho, ...
    ISO.isobath{1}(1,:),ISO.isobath{1}(2,:));

fi = figure('Color','w','Units','pixels','Position',[50 50 1230 600]);
% axes sized to the map aspect (daspect 1) so the plot box fills the axes
axY = 0.27; axH = 0.66;
axW = axH * fi.Position(4) * diff(xl)/diff(yl) / fi.Position(3);
axX = [0.06, 0.06 + axW + 0.012];

for s = 1:2
    ax(s) = axes('Position',[axX(s) axY axW axH]); hold on

    [u_plot,v_plot,qlon,qlat] = vel_plot_make(Mygrid,150,150,1, ...
        S(s).u_upper,S(s).v_upper);
    P = S(s).P; P(~region) = NaN;
    top_view_plot(Mygrid,P,u_plot,v_plot,qlon,qlat,sV,xl,yl,100*[-1 1],1)

    % land / missing data: same pcolor cell geometry as P, so no gap
    gray = ~logical(Mygrid.mask_rho) | (insideIso & isnan(P));
    hg = pcolor(Mygrid.lon_rho,Mygrid.lat_rho,zeros(size(P)));
    set(hg,'FaceColor',cIsl,'EdgeColor','none','FaceAlpha','flat', ...
        'AlphaData',double(gray),'AlphaDataMapping','none');
    hq = findobj(ax(s),'Type','quiver');
    set(hq,'LineWidth',0.5); uistack(hq,'top');                % currents above gray

    % form-drag arrows
    BT = [S(s).BT_X S(s).BT_Y]; BC = [S(s).BC_X S(s).BC_Y];
    draw_force(center,sF*BT,cBT);
    draw_force(center,sF*BC,cBC);
    draw_force(center,sF*(BT+BC),cSUM);

    % axes styling
    colormap(ax(s),balance); clim(ax(s),100*[-1 1]);
    xt = 55.2:0.1:55.8; yt = -4.9:0.1:-4.5;
    set(ax(s),'FontSize',fs,'Box','on','Layer','top','Color','w', ...
        'XTick',xt,'YTick',yt,'XTickLabelRotation',45, ...
        'XTickLabel',compose('%.1f%sE',xt',char(176)), ...
        'YTickLabel',compose('%.1f%sS',abs(yt)',char(176)));
    xlim(xl); ylim(yl);
    text(ax(s),0,1.01,panel(s),'Units','normalized','FontSize',fs+3, ...
        'VerticalAlignment','bottom');
end
set(ax(2),'YTickLabel',[]);

cb = colorbar(ax(2));
set(ax,{'Position'},{[axX(1) axY axW axH]; [axX(2) axY axW axH]});  % undo colorbar shrink
cb.Position = [axX(2)+axW+0.012 axY 0.013 axH];
cb.FontSize = fs; cb.Ticks = -100:20:100;
annotation(fi,'textbox',[cb.Position(1)-0.03 axY+axH+0.002 0.08 0.05], ...
    'String',"{\itp}'_{\itbot} [Pa]",'Interpreter','tex','EdgeColor','none', ...
    'FontSize',fs+1,'HorizontalAlignment','center','VerticalAlignment','bottom');

% ---- shared legend (south outside, centred under both panels) ----
% legend axes uses the same deg-per-pixel as the maps, so arrow lengths match
lgW = 0.46; lgH = 0.10;
lgX = (axX(1) + axX(2) + axW)/2 - lgW/2; lgY = 0.065;
degPerNorm = diff(xl)/axW;                                   % deg per normalized x
xspan = lgW*degPerNorm;
yspan = xspan * (lgH*fi.Position(4)) / (lgW*fi.Position(3));
lg = axes('Position',[lgX lgY lgW lgH],'XLim',[0 xspan],'YLim',[0 yspan], ...
    'DataAspectRatio',[1 1 1],'XTick',[],'YTick',[],'Box','on','LineWidth',0.6, ...
    'Color','w');
hold(lg,'on');
colX = xspan*[0.035 0.515]; rowY = yspan*[0.70 0.28]; gapT = 0.02;
items = { ...
    'k',  sV*Vref, 'Current, 0.5 [m/s]'; ...
    cBT,  sF*Fref, '{\bf\itF}_{\bf\itBT}, 2 (10^7) [N]'; ...
    cBC,  sF*Fref, '{\bf\itF}_{\bf\itBC}, 2 (10^7) [N]'; ...
    cSUM, sF*Fref, '{\bf\itF}_{\bf\itBT}+ {\bf\itF}_{\bf\itBC}, 2 (10^7) [N]'};
pos = [1 1; 1 2; 2 1; 2 2];                                  % [row col]
for k = 1:4
    x0 = colX(pos(k,2)); y0 = rowY(pos(k,1));
    if k == 1
        quiver(lg,x0,y0,items{k,2},0,0,'k','LineWidth',0.6,'MaxHeadSize',0.6);
    else
        quiver(lg,x0,y0,items{k,2},0,0,'Color',items{k,1},'LineWidth',3.5, ...
            'MaxHeadSize',0.5);
    end
    text(lg,x0 + max(sV*Vref,sF*Fref) + gapT,y0,items{k,3},'FontSize',fs,'Interpreter','tex', ...
        'VerticalAlignment','middle');
end

exportgraphics(fi,fullfile(datadir,"figure5.png"),'Resolution',300);

%% ---------------- local functions ----------------
function draw_force(p0,d,col)
    quiver(p0(1),p0(2),d(1),d(2),0,'Color',col,'LineWidth',3.5, ...
        'MaxHeadSize',0.5,'AutoScale','off');
end
