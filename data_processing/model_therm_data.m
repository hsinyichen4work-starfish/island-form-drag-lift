clear;clc;

addpath(genpath('/home/hyc006/matlab_tool'));
addpath(genpath('/home/hyc006/MATLAB_CODE'));
cd("/zdata/seychelles_output/seychelles_notides")
file = dir("*his*.nc");
ni_var = ncinfo(convertCharsToStrings(file(2).name));

T0_x = [55.4669   55.5383   55.5278   55.5357   55.5008  55.4722  55.4616   55.3728   55.4299];
T0_y = [-4.5801   -4.6807   -4.7778   -4.8057   -4.7949  -4.7598  -4.7435   -4.6324   -4.5769];
therm_loc_comp = T0_x + 1i * T0_y;

Mygrid = Mygrid_realistic_made(file(1));
grid_loc_comp = Mygrid.lon_rho + 1i * Mygrid.lat_rho;
grid_loc_comp(Mygrid.Bath < 15) = NaN;
min_loc_num = NaN(1,length(therm_loc_comp));
therm_model_loc_comp = NaN(1,length(therm_loc_comp));
loc_bath = NaN(1,length(therm_loc_comp));
for j = 1 : length(therm_loc_comp)
    [minv,min_loc_num(j)] = min(abs(grid_loc_comp - therm_loc_comp(j)),[],"all");
    therm_model_loc_comp(j) = Mygrid.lon_rho(min_loc_num(j)) + 1i* Mygrid.lat_rho(min_loc_num(j));
    loc_bath(j) = Mygrid.Bath(min_loc_num(j));
end
%% 

cd("~/Seychelles_proc/")
x1 = 55.15; x2 = 55.82; y1 = -4.92; y2 = -4.46;
close all; figure(1); hold on
top_view_plot(Mygrid,Mygrid.Bath, [],[],[],[],0.1,[x1 x2],[y1 y2],8*[-1 1],0)
scatter(T0_x,T0_y,[],"red","filled")
scatter(real(therm_model_loc_comp),imag(therm_model_loc_comp),[],"blue","filled")
saveas(gcf,"test_loc.png")
%% 
cd("/zdata/seychelles_output/seychelles_notides")
file = dir("*his*.nc");
variables_need = ["ocean_time","temp"];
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
therm_loc_temp = NaN(size(temp,3),size(temp,4),length(therm_loc_comp));
for j = 1 : size(temp,4)
    disp(datestr(time(j)))
    for k = 1 : size(temp,3)
        dum = squeeze(temp(:,:,k,j));
        for m = 1 : length(therm_loc_comp)
            therm_loc_temp(k,j,m) = dum(min_loc_num(m));
        end
    end
end

for m = 1 : length(therm_loc_comp)
    disp(append("m = ",num2str(m)))
    therm_depth_profile = loc_bath(m)*Mygrid.cs_r;
    if min(therm_depth_profile) > -15
        for j = 1 : size(temp,4)
            therm_15_temp(j,m) = therm_loc_temp(1,j,m);
        end
    else
        for j = 1 : size(temp,4)
            therm_15_temp(j,m) = interp1(therm_depth_profile, ...
                squeeze(therm_loc_temp(:,j,m)),-15);
        end
    end
end

cd("/home/hyc006/Seychelles_proc/");
save("therm_loc_model_temp","time","therm_15_temp");

    