clear;clc;

addpath(genpath('/home/hyc006/matlab_tool'));
addpath(genpath('/home/hyc006/MATLAB_CODE'));
cd("/zdata/seychelles_output/seychelles_notides")
file = dir("*his*.nc");
ni_var = ncinfo(convertCharsToStrings(file(2).name));

Mygrid = Mygrid_realistic_made(file(1));
grid_loc_comp = Mygrid.lon_rho + 1i * Mygrid.lat_rho;

[resort_x,resort_y] = isobath_xy; poly = polyshape(resort_x,resort_y);
[x,y] = centroid(poly); R = 0.25;

ang_grid = angle(grid_loc_comp - (x + 1i * y));

circ = (x + R * cos(linspace(-pi,pi,100))) + 1i * (y + R * sin(linspace(-pi,pi,100)));
cd ~
close all; figure; clf; 
top_view_plot(Mygrid,double(region),[],[],[],[],0, ...
    max_min(Mygrid.lon_rho),max_min(Mygrid.lat_rho),[0 1],white)
scatter(real(circ),imag(circ),[],"red","filled")
saveas(gcf,"test.fig")

circ_region = inpolygon2d(Mygrid.lon_rho,Mygrid.lat_rho, ...
    real(circ),imag(circ)) & Mygrid.mask_rho;
%% 
cd("/zdata/seychelles_output/seychelles_notides")
file = dir("*his*.nc");
variables_need = ["ocean_time","zeta"];
dummy = read_roms_variables(file,variables_need);
fields = fieldnames(dummy);
for k = 1 : length(fields)
    if k < length(fields)
        fields(k) = {char(append(fields(k),","))};
    else
        fields(k) = {char(fields(k))};
    end
end
eval(append("[",string(strjoin(fields)),"] = merge_dummy(dummy);"));

time = ocean_time/(60*60*24) + ...
                    datenum(datetime('0001-01-01 00:00:00'));
%% make_temp_depth_time_therm
cd("/home/hyc006/field_data");
load("upstream_velocity_no_tide_his.mat")

vel_comp = on_plat_u + 1i * on_plat_v;

for t = 1 : size(zeta,3)
    disp(datestr(time(t)))
    [angdiffgrid] = angdiff2d(ang_grid,angle(vel_comp(t)));
    dum = squeeze(zeta(:,:,t));
    zeta_avg = mean(dum(circ_region),"all","omitmissing");
    region = circ_region & abs(angdiffgrid) < deg2rad(20);
    region_average_zeta(t) = mean(dum(region)-zeta_avg,"all","omitmissing");
end
time = time(1:size(zeta,3));
save("inwake_zeta","time","region_average_zeta");

figure
plot(time,region_average_zeta)
saveas(gcf,"test.fig")