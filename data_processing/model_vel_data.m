clear;clc;

addpath(genpath('/home/hyc006/matlab_tool'));
addpath(genpath('/home/hyc006/MATLAB_CODE'));
cd("/zdata/seychelles_output/seychelles_notides")
file = dir("*his*.nc");
ni_var = ncinfo(convertCharsToStrings(file(2).name));

chain_east = [55.65, -4.67];
chain_loc_comp = chain_east(1) + 1i * chain_east(2);

Mygrid = Mygrid_realistic_made(file(1));
grid_loc_comp_u = Mygrid.lon_u + 1i * Mygrid.lat_u;
grid_loc_comp_v = Mygrid.lon_v + 1i * Mygrid.lat_v;

[minu,min_loc_num_u] = min(abs(grid_loc_comp_u - chain_loc_comp),[],"all");
[minv,min_loc_num_v] = min(abs(grid_loc_comp_v - chain_loc_comp),[],"all");
loc_bath_u = Mygrid.Bath_u(min_loc_num_u);
loc_bath_v = Mygrid.Bath_v(min_loc_num_v);

%% 
cd("/zdata/seychelles_output/seychelles_notides")
file = dir("*his*.nc");
variables_need = ["ocean_time","ubar","vbar"];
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
loc_u = NaN(1,size(time,1)); loc_v = NaN(1,size(time,1));
for j = 1 : size(time,1)
    disp(datestr(time(j)))
    dum = squeeze(ubar(:,:,j)); loc_u(j) = dum(min_loc_num_u);
    dum = squeeze(vbar(:,:,j)); loc_v(j) = dum(min_loc_num_v);
end

cd("/home/hyc006/field_data");
save("chain_loc_model_vel","time","loc_u","loc_v");

    