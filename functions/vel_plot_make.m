function [u_plot,v_plot,vel_plot_lon,vel_plot_lat] = vel_plot_make(Mygrid,lon_num,lat_num, ...
    time_length,ubar,vbar)

% Determine which grid the variable is on
if isequal(size(ubar,[1,2]), size(Mygrid.lon_rho))
    lon_use_u = Mygrid.lon_rho; lat_use_u = Mygrid.lat_rho;
elseif isequal(size(ubar,[1,2]), size(Mygrid.lon_u))
    lon_use_u = Mygrid.lon_u; lat_use_u = Mygrid.lat_u;
elseif isequal(size(ubar,[1,2]), size(Mygrid.lon_v))
    lon_use_u = Mygrid.lon_v; lat_use_u = Mygrid.lat_v;
elseif isequal(size(ubar,[1,2]), size(Mygrid.lon_psi))
    lon_use_u = Mygrid.lon_psi; lat_use_u = Mygrid.lat_psi;
else
    error('Size of variable must match known Mygrid fields.');
end
if isequal(size(vbar,[1,2]), size(Mygrid.lon_rho))
    lon_use_v = Mygrid.lon_rho; lat_use_v = Mygrid.lat_rho;
elseif isequal(size(vbar,[1,2]), size(Mygrid.lon_u))
    lon_use_v = Mygrid.lon_u; lat_use_v = Mygrid.lat_u;
elseif isequal(size(vbar,[1,2]), size(Mygrid.lon_v))
    lon_use_v = Mygrid.lon_v; lat_use_v = Mygrid.lat_v;
elseif isequal(size(vbar,[1,2]), size(Mygrid.lon_psi))
    lon_use_v = Mygrid.lon_psi; lat_use_v = Mygrid.lat_psi;
else
    error('Size of variable must match known Mygrid fields.');
end



c1_1 = linspace(min(Mygrid.lon_psi,[],"all"),max(Mygrid.lon_psi,[],"all"),lon_num);
c2_1 = linspace(min(Mygrid.lat_psi,[],"all"),max(Mygrid.lat_psi,[],"all"),lat_num);

u_plot = NaN(length(c1_1),length(c2_1),time_length);
v_plot = NaN(length(c1_1),length(c2_1),time_length);
vel_plot_lon = repmat(c1_1',1,length(c2_1));
vel_plot_lat = repmat(c2_1,length(c1_1),1);

for t = 1 : time_length
    % fprintf(append(['t = ',num2str(t),' \n']));
    u_plot(:,:,t) = griddata(lon_use_u,lat_use_u,squeeze(ubar(:,:,t)),vel_plot_lon,vel_plot_lat);
    v_plot(:,:,t) = griddata(lon_use_v,lat_use_v,squeeze(vbar(:,:,t)),vel_plot_lon,vel_plot_lat);
end

% save("vel_plot","u_plot","v_plot","vel_plot_lon","vel_plot_lat");