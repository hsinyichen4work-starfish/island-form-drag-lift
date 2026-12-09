%% figure7.m
% Calculated drag coefficients vs. flow steadiness ratio |u_mean| / std(|u|).
%   (a-1) barotropic : C_D(mean flow)  and C_D(time-averaged stress, u|u|)
%   (b-1) baroclinic : same, using F_BC
%   (a-2),(b-2) insets: histograms of the calculated drag coefficients
% Based on CODE/backup_first/cd_comp_plot.m (figures 422, 461, 462).
%
% Needs in this folder: drag_calculation.mat, upstream_velocity_no_tide_his.mat
% Binning reimplements BinDat2.m (lab/matlab_tool/MATLABTOOL, GP 2010) locally:
% same bins / mean / std / min-count; avoids its nanstd (Statistics Toolbox).
% Output: figure7.png

clear; clc; close all;
datadir = drag_data_dir();   % set in functions/drag_data_dir.m
cd(datadir);

%% ---------------- load ----------------
VUP  = load('upstream_velocity_no_tide_his.mat');
DRAG = load('drag_calculation.mat');            % BT_X BT_Y BC_X BC_Y time
time = VUP.time;
FBTx = DRAG.BT_X;       FBTy = DRAG.BT_Y;
FBCx = DRAG.BC_X*9.81;  FBCy = DRAG.BC_Y*9.81;  % same g factor as original
u_plat = interp1(VUP.time,VUP.on_plat_u,time);
v_plat = interp1(VUP.time,VUP.on_plat_v,time);

%% ---------------- running 10-day windows (50% overlap) ----------------
dday = 10; ti = time(1)+dday/2 : dday/2 : time(end)-dday/2;
n = numel(ti);
[umn,vmn,Vstd0,uss2mn,vss2mn,BTXmn,BTYmn,BCXmn,BCYmn] = deal(nan(1,n));
for i = 1:n
    k  = time >= ti(i)-dday/2 & time < ti(i)+dday/2;
    sp = hypot(u_plat(k),v_plat(k));
    umn(i) = mean(u_plat(k));   vmn(i) = mean(v_plat(k));
    Vstd0(i)  = std(sp);                         % std of speed
    uss2mn(i) = mean(u_plat(k).*sp);             % mean of u|u|
    vss2mn(i) = mean(v_plat(k).*sp);
    BTXmn(i) = mean(FBTx(k)); BTYmn(i) = mean(FBTy(k));
    BCXmn(i) = mean(FBCx(k)); BCYmn(i) = mean(FBCy(k));
end
Vmn    = hypot(umn,vmn);           % |mean velocity|
Vss2mn = hypot(uss2mn,vss2mn);     % |mean u|u||
FBTmn  = hypot(BTXmn,BTYmn);
FBCmn  = hypot(BCXmn,BCYmn);

%% ---------------- drag coefficients ----------------
Vth = 0;     % no low-velocity cutoff (matches paper; original script also tried 0.03)
msk = double(Vmn > Vth); msk(~msk) = NaN;
H = 60; rho = 1025; A = 30e3*H;              % frontal area [m^2]

CDmn     = msk.*FBTmn./(0.5*rho*A*Vmn.^2);   % C_D from mean flow     (BT)
CDssmn   = msk.*FBTmn./(0.5*rho*A*Vss2mn);   % C_D from mean u|u|     (BT)
CDbcmn   = msk.*FBCmn./(0.5*rho*A*Vmn.^2);   % (BC)
CDbcssmn = msk.*FBCmn./(0.5*rho*A*Vss2mn);   % (BC)

VR  = Vmn./Vstd0;                            % steadiness ratio
xmx = 3; dVR = 0.2; VRb = dVR/2 : dVR : xmx-dVR/2; nth = 5;
[CDmnb,  CDmnsx]   = bin_mean_std(VR,CDmn,    VRb,dVR,nth,0);
[CDssb,  CDsssx]   = bin_mean_std(VR,CDssmn,  VRb,dVR,nth,0);
[CDbcmnb,CDbcmnsx] = bin_mean_std(VR,CDbcmn,  VRb,dVR,nth,0);
[CDbcssb,CDbcsssx] = bin_mean_std(VR,CDbcssmn,VRb,dVR,nth,0);

%% ---------------- plot ----------------
% C_D-bar (mean flow): gray;  C_Dt (time-averaged stress): black
lc = [0.62 0.62 0.62; 0 0 0]; fs = 13;
mk = {'o','s'};                 % C_D-bar: small circles, C_Dt: small squares
fi = figure('Color','w','Units','pixels','Position',[50 50 1300 680]);

axX = [0.065 0.545]; axW = 0.42; axY = 0.20; axH = 0.73;
P(1).pts = {CDmn,CDssmn};     P(1).bin = {CDmnb,CDssb};     P(1).sd = {CDmnsx,CDsssx};
P(1).ttl = 'Barotropic';      P(1).tag = 'a';
P(2).pts = {CDbcmn,CDbcssmn}; P(2).bin = {CDbcmnb,CDbcssb}; P(2).sd = {CDbcmnsx,CDbcsssx};
P(2).ttl = 'Baroclinic';      P(2).tag = 'b';

for p = 1:2
    % ---- main panel: scatter + bin means (open circles) + 1 std ----
    ax(p) = axes('Position',[axX(p) axY axW axH]); hold on
    for c = [2 1]                 % black first, gray drawn on top
        h(c) = plot(VR,P(p).pts{c},mk{c},'Color',lc(c,:),'MarkerFaceColor',lc(c,:), ...
            'MarkerSize',3.5);
    end
    for c = [2 1]                 % black first, gray drawn on top
        errorbar(VRb,P(p).bin{c},P(p).sd{c},'Color',lc(c,:),'LineStyle','none', ...
            'LineWidth',0.8,'CapSize',6);
        plot(VRb,P(p).bin{c},'-o','Color',lc(c,:),'LineWidth',2,'MarkerSize',8, ...
            'MarkerFaceColor','w');
    end
    xlim([0 xmx]); ylim([0 30]); grid on; box on
    set(ax(p),'FontSize',fs,'XTick',0:0.5:3,'YTick',0:5:30);
    xlabel('$|\overline{U_{plat}}|\,/\,\sigma_{12d}$','Interpreter','latex','FontSize',fs+3);
    if p == 1, ylabel('Calculated drag coefficient','FontSize',fs+2); end
    title(P(p).ttl,'FontSize',fs+3,'FontWeight','bold');
    text(ax(p),0,1.005,"("+P(p).tag+"-1)",'Units','normalized','FontSize',fs+2, ...
        'VerticalAlignment','bottom');

    % ---- inset histogram ----
    ai = axes('Position',[axX(p)+0.175 axY+0.615*axH 0.225 0.355*axH]); hold on
    edges = 0:1:70;                                    % same bin edges for both
    for c = [2 1]                 % black first, gray drawn on top
        histogram(ai,P(p).pts{c},'BinEdges',edges,'DisplayStyle','stairs', ...
            'EdgeColor',lc(c,:),'LineWidth',1.5);
    end
    xlim(ai,[-2 72]); box(ai,'on');
    set(ai,'FontSize',fs-1,'XTick',0:10:70,'Color','w');
    xlabel(ai,'Calculated drag coefficient','FontSize',fs-1);
    title(ai,'data points','FontSize',fs-1,'FontWeight','normal', ...
        'Units','normalized','Position',[0 1.0],'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom');
    text(ai,0.97,0.93,"("+P(p).tag+"-2)",'Units','normalized','FontSize',fs+2, ...
        'HorizontalAlignment','right','VerticalAlignment','top');
end

% ---- one shared legend, south outside ----
lgd = legend(ax(1),h,{'$C_{\bar{D}}$  (mean flow)','$C_{D_t}$  (time-averaged stress)'}, ...
    'Interpreter','latex','Orientation','horizontal','FontSize',fs+2,'AutoUpdate','off');
lgd.Units = 'normalized';
lgd.Position(1:2) = [0.5 - lgd.Position(3)/2, 0.015];
set(ax,{'Position'},{[axX(1) axY axW axH]; [axX(2) axY axW axH]});

exportgraphics(fi,fullfile(datadir,"figure7.png"),'Resolution',300);

%% ---------------- local functions ----------------
function [yb,sx] = bin_mean_std(x,y,Xctr,Xwid,nth,~)
% Equivalent of BinDat2(x,y,Xctr,Xwid,nth,0): bin mean and std of y in
% open bins (Xctr +/- Xwid/2); NaN where fewer than nth points.
    x = x(:); y = y(:);
    yb = nan(size(Xctr)); sx = yb;
    for i = 1:numel(Xctr)
        k = x > Xctr(i)-Xwid/2 & x < Xctr(i)+Xwid/2 & ~isnan(y);
        if nnz(k) >= nth
            yb(i) = mean(y(k)); sx(i) = std(y(k));
        end
    end
end
