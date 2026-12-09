clear;clc;
addpath(genpath('/home/hyc006/matlab_tool'));
addpath(genpath('/home/hyc006/MATLAB_CODE'));

cd("/home/hyc006/field_data/thermdata_raw");

%% 
dt = (1/6)/24; % dt = 10min
new_time_window = datenum("2016/01/01") : dt : datenum("2018/12/31");
temp = NaN(9,length(new_time_window));
figure(1); hold on
line_c = jet(9);

time_num = ["FC1","FC2","FC3","FC4","FC5","FC6"];
therm_num = ["T01","T02","T03","T05","T06","T06A","T06B","T07","T08"];

for j = 1 : length(time_num)
    for k = 1 : length(therm_num)
        filename = append(time_num(j),therm_num(k),".csv");
        if isfile(filename)
            disp(append("read file : ",filename))
            table_dum = readtable(filename);
            DATESTR = append(string(table_dum.Date)," ",string(table_dum.Time));
            DATE_NUM = datenum(DATESTR,"yyyy-mm-dd HH:MM:SS");
            damp = 1.7; %1.7 day
            [newtime,newtemp] = big_fuc_crop(DATE_NUM,table_dum.Temperature,damp);
            time_use_dum = find(new_time_window >= min(newtime) & ...
                                    new_time_window <= max(newtime));
            temp(k,time_use_dum) = interp1(newtime, ...
                    newtemp,new_time_window(time_use_dum));
                plot(newtime,newtemp,"Color",line_c(k,:));
            saveas(gcf,"test.png")
        end
    end
end
saveas(gcf,"therm_data.png")

time = new_time_window;
save("redo_t0_temp","time","temp")
