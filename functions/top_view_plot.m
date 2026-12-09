function top_view_plot(Mygrid, variable, u_plot, v_plot, vel_plot_lon, vel_plot_lat, ...
    scale, xl, yl, cl,white)

if nargin < 11
    white = false;                               
end


% Determine which grid the variable is on
if isequal(size(variable), size(Mygrid.lon_rho))
    lon_use = Mygrid.lon_rho; lat_use = Mygrid.lat_rho;
elseif isequal(size(variable), size(Mygrid.lon_u))
    lon_use = Mygrid.lon_u; lat_use = Mygrid.lat_u;
elseif isequal(size(variable), size(Mygrid.lon_v))
    lon_use = Mygrid.lon_v; lat_use = Mygrid.lat_v;
elseif isequal(size(variable), size(Mygrid.lon_psi))
    lon_use = Mygrid.lon_psi; lat_use = Mygrid.lat_psi;
else
    error('Size of variable must match known Mygrid fields.');
end

% Plotting
pcolor(lon_use, lat_use, variable); shading flat; 
if ~isempty(cl)
    clim(cl)
end
hold on;

vv = max(Mygrid.Bath, [], "all") * 0.95 * [1, 1]; 
%contour(Mygrid.lon_rho, Mygrid.lat_rho, Mygrid.Bath, vv, "LineWidth", 2, "EdgeColor", "g");

% Only plot quiver if all required inputs are non-empty
if ~isempty(u_plot) && ~isempty(v_plot) && ~isempty(vel_plot_lon) && ~isempty(vel_plot_lat)
    quiver(vel_plot_lon, vel_plot_lat, scale * u_plot, scale * v_plot, 0, "Color", "k");
end

% Reference arrow
xdum = xl(1) + 0.15 * (xl(2) - xl(1)); 
xdum2 = xl(1) + 0.155 * (xl(2) - xl(1));
ydum = yl(1) + 0.85 * (yl(2) - yl(1));
%quiver(xdum, ydum, scale * 0.1, 0, "off", "Color", "b", "MaxHeadSize", 8);
%quiver(xdum, ydum, 0, -scale * 0.1, "off", "Color", "b", "MaxHeadSize", 8);
%text(xdum2, ydum, "0.1m/s", "Color", "b");
if ~white
    set(gca,'Color',0.75*[1 1 1]);
end
hold on;
daspect([1 1 1])
xlim(xl); ylim(yl);
