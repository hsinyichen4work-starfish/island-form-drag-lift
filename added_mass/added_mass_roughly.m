%% added_mass_roughly.m
% Rough scale comparison: inertial (added-mass) force vs form drag.
%   D_inertial = C_M * rho0 * V * |dU/dt|,  C_M = 1 + width/L (assumed, not fitted)
%   D_form     = |F_BT + F_BC|
% Runnable copy of CODE/backup_first/added_mass_roughly.m using only files in
% this folder (upstream_velocity_no_tide_his.mat, drag_calculation.mat).
% Changes from the original: local paths, local midpoints(), printed summary.

clear; clc; close all;
dataDir = drag_data_dir();   % set in functions/drag_data_dir.m
if isempty(dataDir), dataDir = pwd; end

VUP  = load(fullfile(dataDir, 'upstream_velocity_no_tide_his.mat'));
DRAG = load(fullfile(dataDir, 'drag_calculation.mat'));
time = VUP.time;
DRAG.BC_X = DRAG.BC_X * 9.81;
DRAG.BC_Y = DRAG.BC_Y * 9.81;

%% Raw (12-hourly) estimate
u = VUP.on_plat_u; v = VUP.on_plat_v;

rho0  = 1025;
L = 30000; H = 60; width = 15000;
V = L * H * width;                              % [m^3]

dUdt = ((diff(u)./(diff(time)*86400)).^2 + ...
        (diff(v)./(diff(time)*86400)).^2).^0.5;  % |acceleration| [m/s^2]

C_M = 1 + (width/L);

D_inertial = C_M .* rho0 .* V .* dUdt;
D_form     = abs((DRAG.BT_X + DRAG.BC_X) + 1i*(DRAG.BT_Y + DRAG.BC_Y));
ratio_raw  = D_inertial ./ interp1(time, D_form, midpoints(time));

figure(1); clf; hold on
plot(midpoints(time), D_inertial); plot(time, D_form)
legend('D_{inertial}', 'D_{form}'); datetick('x', 'mmm yyyy', 'keeplimits'); ylabel('[N]')
title('Raw (12-hourly)')

figure(2); clf; hold on
plot(midpoints(time), ratio_raw); datetick('x', 'mmm yyyy', 'keeplimits')
ylabel('D_{inertial} / D_{form}'); title('Raw (12-hourly)')

%% Running N-day windows
dday = 10; ti = time(1)+dday/2 : dday/2 : time(end)-dday/2;
[umn, vmn, BTXmn, BTYmn, BCXmn, BCYmn] = deal(NaN(size(ti)));
for i = 1:length(ti)
    ndum = find(time >= ti(i)-dday/2 & time < ti(i)+dday/2);
    umn(i)   = mean(u(ndum));         vmn(i)   = mean(v(ndum));
    BTXmn(i) = mean(DRAG.BT_X(ndum)); BTYmn(i) = mean(DRAG.BT_Y(ndum));
    BCXmn(i) = mean(DRAG.BC_X(ndum)); BCYmn(i) = mean(DRAG.BC_Y(ndum));
end

dUdtmn = ((diff(umn)./(diff(ti)*86400)).^2 + ...
          (diff(vmn)./(diff(ti)*86400)).^2).^0.5;
D_inertialmn = C_M .* rho0 .* V .* dUdtmn;
D_formmn     = abs((BTXmn + BCXmn) + 1i*(BTYmn + BCYmn));
ratio_mn     = D_inertialmn ./ interp1(ti, D_formmn, midpoints(ti));

figure(11); clf; hold on
plot(midpoints(ti), D_inertialmn); plot(ti, D_formmn)
legend('D_{inertial}', 'D_{form}'); datetick('x', 'mmm yyyy', 'keeplimits'); ylabel('[N]')
title(sprintf('%d-day running windows', dday))

figure(21); clf; hold on
plot(midpoints(ti), ratio_mn); datetick('x', 'mmm yyyy', 'keeplimits')
ylabel('D_{inertial} / D_{form}'); title(sprintf('%d-day running windows', dday))

%% Summary
fprintf('\nadded_mass_roughly: C_M = %.2f, V = %.2e m^3\n', C_M, V);
fprintf('  raw 12-h : median D_inertial = %.2e N, median D_form = %.2e N, median ratio = %.2f\n', ...
    median(D_inertial), median(D_form), median(ratio_raw, 'omitnan'));
fprintf('  %d-day   : median D_inertial = %.2e N, median D_form = %.2e N, median ratio = %.2f\n', ...
    dday, median(D_inertialmn), median(D_formmn), median(ratio_mn, 'omitnan'));

%% ===================== local functions =====================
function m = midpoints(x)
    m = (x(1:end-1) + x(2:end)) / 2;
end
