clear;clc; delete(gcp('nocreate'));

% myCluster = parcluster('local');
% delete(myCluster.Jobs)

addpath(genpath('/home/hyc006/matlab_tool'));
addpath(genpath('/home/hyc006/MATLAB_CODE'));

cd("/zdata/seychelles_output/seychelles_notides");
file = dir("*his*.nc"); file(end) = [];
variables_need = ["ocean_time","zeta"];
dummy = read_roms_variables(file,variables_need);
fields = fieldnames(dummy);
for j = 1 : length(fields)
    if j < length(fields)
        fields(j) = {char(append(fields(j),","))};
    else
        fields(j) = {char(fields(j))};
    end
end
eval(append("[",string(strjoin(fields)),"] = merge_dummy(dummy);"));
time = ocean_time'/(60*60*24) + datenum(datetime('0001-01-01 00:00:00'));

Mygrid = Mygrid_realistic_made(file(1));
%% 
[x_m, y_m] = lonlat_to_meter_grid(Mygrid.lon_rho,Mygrid.lat_rho,55.5, -4.5);

grad_x = NaN(1,size(zeta,3));grad_y=grad_x;
for j = 1 : size(zeta,3) 
    disp(datestr(time(j)))
    [M] = fit_2d(x_m, y_m, ...
        squeeze(zeta(:,:,j)),'poly11');
    grad_x(j) = M.p10; grad_y(j) = M.p01;
end

cd("~/Seychelles_proc/real_flux/");
save("real_ssh_gradient","time","grad_x","grad_y","Mygrid")