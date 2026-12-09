function [BT_X,BT_Y,BC_X,BC_Y,pressure] = get_drag(Mygrid,rho,zeta,region,dep_z)

hx = diff(Mygrid.Bath, 1, 1); hy = diff(Mygrid.Bath, 1, 2);
dx = regrid_data2d(Mygrid,1./Mygrid.pm, 'u');
dy = regrid_data2d(Mygrid,1./Mygrid.pn, 'v');
hx_m = hx ./ dx; hy_m = hy ./ dy;
dx_rho = 1./Mygrid.pm; dy_rho = 1./Mygrid.pn;
hx_rho = regrid_data2d(Mygrid, hx_m, 'rho');
hy_rho = regrid_data2d(Mygrid, hy_m, 'rho');
dxdy = dx_rho .* dy_rho;

g = 9.81; sz = size(rho);
if length(sz) < 4; sz = [sz 1]; end

% --- Pressure integration setup ---
% INPOLY = in_rectangular(Mygrid.lon_rho,Mygrid.lat_rho, ...
%     [54.9038   56.1438],[-5.1355   -3.8955]);
INPOLY = region;
rho_upper = upperlayer_cal(Mygrid,rho,-33);
rho_0 = mean(rho_upper(INPOLY),"omitmissing");
rho_back = 1000 + rho_0;

p_int = NaN(sz(1), sz(2), sz(4));
FD.barotropic_x = NaN(sz(1), sz(2), sz(4));
FD.barotropic_y = NaN(sz(1), sz(2), sz(4));
FD.baroclinic_x = NaN(sz(1), sz(2), sz(4));
FD.baroclinic_y = NaN(sz(1), sz(2), sz(4));

for t = 1 : sz(4)
    fprintf(append(['t = ',num2str(t),' \n']))
    rho_z = make_data_zgrid(Mygrid, rho(:,:,:,t), dep_z);
    rho_bar = mean(mean(rho_z - rho_0, 1, "omitnan"), 2, "omitnan");
    rho_p = rho_z - rho_0 - repmat(rho_bar, sz(1), sz(2), 1);

    dum_z =zeta(:,:,t);
    zeta_mean = mean(dum_z(INPOLY),"all","omitmissing");

    % --- Integrate pressure anomalies ---
    for j = 1:sz(1)
        for k = 1:sz(2)
            if region(j,k)
                dum = ~isnan(squeeze(rho_p(j,k,:)));
                p_int(j,k,t) = trapz(dep_z(dum), squeeze(rho_p(j,k,dum)));
            end
        end
    end

    zeta_t = zeta(:,:,t); zeta_t(~region) = NaN;
    pint_t = p_int(:,:,t);
    zeta_anom = zeta_t - zeta_mean;  % remove mean

    FD.barotropic_x(:,:,t) = -g * rho_back * zeta_anom .* hx_rho .* dxdy;
    FD.barotropic_y(:,:,t) = -g * rho_back * zeta_anom .* hy_rho .* dxdy;
    FD.baroclinic_x(:,:,t) = -g * pint_t .* hx_rho .* dxdy;
    FD.baroclinic_y(:,:,t) = -g * pint_t .* hy_rho .* dxdy;

    pressure(:,:,t) = g * pint_t + (g * rho_back * zeta_anom);

    % --- Time series sum ---
    BT_X = squeeze(sum(FD.barotropic_x, [1 2], 'omitnan'));
    BT_Y = squeeze(sum(FD.barotropic_y, [1 2], 'omitnan'));
    BC_X = squeeze(sum(FD.baroclinic_x, [1 2], 'omitnan'));
    BC_Y = squeeze(sum(FD.baroclinic_y, [1 2], 'omitnan'));
end