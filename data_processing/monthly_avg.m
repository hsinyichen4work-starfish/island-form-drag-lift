clear;clc; delete(gcp('nocreate'));

addpath(genpath('/home/hyc006/matlab_tool'));
addpath(genpath('/home/hyc006/MATLAB_CODE'));

cd("/zdata/seychelles_output/seychelles_notides");    file = dir("*his*.nc");
Mygrid = Mygrid_realistic_made(file(1));

variables_need = ["rho","zeta"];

%% 
time_peiord = [datenum('2015/01/01') datenum('2015/12/31'); ...
                datenum('2016/01/01') datenum('2016/12/31'); ...
                datenum('2017/01/01') datenum('2017/12/31'); ...
                datenum('2018/01/01') datenum('2018/12/31')];
for j = 1 : length(variables_need)
    eval(append("mthavg.",variables_need(j)," = [];"));
end
for k = 1 : size(time_peiord,1)
    file_reach = get_file_reach(file,time_peiord(k,:));
    time_fr = get_real_time(file(file_reach));
    for j = 1 : length(variables_need)
        dummy = read_roms_variables(file(file_reach),variables_need(j));
        
        fields = fieldnames(dummy);
        for m = 1 : length(fields)
            if m < length(fields)
                fields(m) = {char(append(fields(m),","))};
            else
                fields(m) = {char(fields(m))};
            end
        end
    
        eval(append("[",string(strjoin(fields)),"] = merge_dummy(dummy);"));

        eval(append("monthly_avg.",variables_need(j), ...
            " = data_monthly_avg(time_fr,",variables_need(j),")"))
    end

    for j = 1 : length(variables_need)
        eval(append("tf = length(size(",variables_need(j),")) == 4 ;"))
        if tf
            eval(append("mthavg.",variables_need(j), ...
                " = cat(4,mthavg.",variables_need(j), ...
                ",monthly_avg.",variables_need(j),");"))
        else
            eval(append("mthavg.",variables_need(j), ...
                " = cat(3,mthavg.",variables_need(j), ...
                ",monthly_avg.",variables_need(j),");"))
        end
    end
end
cd("/home/hyc006/Seychelles_proc/");
save("monthly_avg_rho_and_zeta","mthavg","-v7.3");