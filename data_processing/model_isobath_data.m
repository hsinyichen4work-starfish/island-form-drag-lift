clear;clc;

addpath(genpath('/home/hyc006/matlab_tool'));
addpath(genpath('/home/hyc006/MATLAB_CODE'));
cd("/zdata/seychelles_output/seychelles_notides")
file = dir("*his*.nc");
ni_var = ncinfo(convertCharsToStrings(file(2).name));

Mygrid = Mygrid_realistic_made(file(1));
M = contour(Mygrid.lon_rho,Mygrid.lat_rho,Mygrid.Bath,25*[1 1],"color","r");
xl = [55.3178   55.5902]; yl = [-4.8214   -4.5490];
[INPOLY] = in_rectangular(M(1,:), M(2,:),xl,yl);
M = M(:,INPOLY);
[resort_x,resort_y] = closest_point_resort(M(1,:), M(2,:),[55.4406 -4.55687]);
isobath25_loc_comp = resort_x + 1i * resort_y;

grid_loc_comp = Mygrid.lon_rho + 1i * Mygrid.lat_rho;
grid_loc_comp(Mygrid.Bath < 15) = NaN;
min_loc_num = NaN(1,length(isobath25_loc_comp));
isobath25_model_loc_comp = NaN(1,length(isobath25_loc_comp));
loc_bath = NaN(1,length(isobath25_loc_comp));
for j = 1 : length(isobath25_loc_comp)
    [minv,min_loc_num(j)] = min(abs(grid_loc_comp - isobath25_loc_comp(j)),[],"all");
    isobath25_model_loc_comp(j) = Mygrid.lon_rho(min_loc_num(j)) + 1i* Mygrid.lat_rho(min_loc_num(j));
    loc_bath(j) = Mygrid.Bath(min_loc_num(j));
end
%% 
cd("~/Seychelles_proc/")
x1 = 55.15; x2 = 55.82; y1 = -4.92; y2 = -4.46;
close all; figure(1); hold on
top_view_plot(Mygrid,Mygrid.Bath, [],[],[],[],0.1,[x1 x2],[y1 y2],8*[-1 1],0)
scatter(resort_x,resort_y,[],"red","filled")
scatter(real(isobath25_model_loc_comp),imag(isobath25_model_loc_comp),[],"blue","filled")
saveas(gcf,"test_loc_iso25.png")
%% 
cd("/zdata/seychelles_output/seychelles_notides");
file = dir("*his*.nc"); file(end) = [];
Mygrid = Mygrid_realistic_made(file(1));
[time_all,file_start,file_end] = get_real_time(file);

dt = mean(diff(time_all)); time_window = 0;
time_sw_callnew = false(1,length(time_all));
time_sw_throwold = false(1,length(time_all));
for j = 1 : length(file_end)
    dum = find(time_all + time_window > file_end(j),1,"first");
    time_sw_callnew(dum) = true;
    dum = find(time_all <= file_end(j),1,"last");
    time_sw_throwold(dum+1) = true;
end
time_sw_callnew(1) = true;
%time_sw_callnew(find(time_sw_callnew,1,"last")) = false;
find(time_sw_callnew)
find(time_sw_throwold)
file_change = find(time_sw_callnew);

isobath25_loc_temp = NaN(length(mygrid.cs_r),length(time_all), ...
    length(isobath25_model_loc_comp));
isobath25_15_temp = NaN(length(time_all),length(isobath25_model_loc_comp));
fnum = 1;
for t = 1 : length(time_all)
    time_stamp_now = time_all(t);
    disp(datestr(time_stamp_now))
    if time_sw_callnew(t) 
        cd("/zdata/seychelles_output/seychelles_notides");
        clear temp
        file_to_load = file(fnum);
        dummy = read_roms_variables(file_to_load,["ocean_time","temp"]);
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
        fnum = fnum + 1;
    end

    for k = 1 : size(temp,3)
        dum = squeeze(temp(:,:,k,t-file_change(fnum-1)+1));
        for m = 1 : length(isobath25_model_loc_comp)
            isobath25_loc_temp(k,t,m) = dum(min_loc_num(m));
        end
    end

    for m = 1 : length(isobath25_model_loc_comp)
        disp(append("m = ",num2str(m)))
        therm_depth_profile = loc_bath(m)*Mygrid.cs_r;
        if min(therm_depth_profile) > -15
            isobath25_15_temp(t,m) = isobath25_loc_temp(1,j,m);
        else
            isobath25_15_temp(t,m) = interp1(therm_depth_profile, ...
                squeeze(isobath25_loc_temp(:,t,m)),-15);
        end
    end
    if time_sw_throwold(t)
        cd("/home/hyc006/Seychelles_proc/");
        save("isobath25_loc_model_temp","time_all","isobath25_15_temp", ...
            "isobath25_loc_temp","isobath25_model_loc_comp");
    end
end

cd("/home/hyc006/Seychelles_proc/");
save("isobath25_loc_model_temp","time_all","isobath25_15_temp", ...
    "isobath25_loc_temp","isobath25_model_loc_comp");
save("isobath25_loc_model_temp","isobath25_model_loc_comp","-append");
%% 
cd("~/field_data")
load("drag_calculation.mat")
dum = ismember(time,time_all);
BC = BC_X(dum) + 1i * BC_Y(dum);
BT = BT_X(dum) + 1i * BT_Y(dum);

[resort_x,resort_y] = isobath_xy;
resort_x = [resort_x resort_x(1)];
resort_y = [resort_y resort_y(1)];
[x,y] = centroid(polyshape(resort_x,resort_y));

for t = 1 : length(time_all)
    [xi,yi] = polyxpoly([x x + real(BT(t))],[y y + imag(BT(t))], ...
            real(isobath25_model_loc_comp),imag(isobath25_model_loc_comp));
    % figure; clf; hold on
    % plot(real(isobath25_model_loc_comp),imag(isobath25_model_loc_comp), ...
    %     "Color","r","LineWidth",2)
    % plot([x x + real(BT(t))],[y y + imag(BT(t))], ...
    %     "Color","b","LineWidth",2)
    % scatter(xi,yi,40,"magenta","filled")
    % xlim(max_min(Mygrid.lon_rho)); ylim(max_min(Mygrid.lat_rho))
    % saveas(gcf,"test.fig")

    tempdum = [];
    clear min_loc_num
    for j = 1 : length(xi)
        [minv,min_loc_num(j)] = min(abs((xi(j) + 1i * yi(j)) - isobath25_loc_comp),[],"all");
        tempdum = [tempdum isobath25_15_temp(t,min_loc_num(j))];
    end

    temp_ano_on25m(t) = mean(tempdum) - mean(isobath25_15_temp(t,:));
end

[N,edges,bin] = histcounts(abs(BT),linspace(0,7*10^8,20));
temp_ano_bin = NaN(1,length(N));
for j = 1 : length(N)
    if N(j) > 20
        temp_ano_bin(j) = mean(temp_ano_on25m(bin == j),"omitmissing");
    end
end



figure; clf; hold on
scatter(abs(BT),temp_ano_on25m,5,"filled")
plot(midpoints(edges),temp_ano_bin,"marker","o","Color","r")
xlabel("drag force mag"); ylabel("temp anomlay BT drag point to")
saveas(gcf,"test.fig")