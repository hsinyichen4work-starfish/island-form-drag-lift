clear; clc;

cd("/Volumes/hyc006/seychelles_whole_process3/")

files = dir("upstream*");
u_total = []; v_total = [];
ubar_total = []; vbar_total = [];
time_total = []; u_p = []; v_p = [];

for j = 1 : length(files)
    fprintf(append(['j = ',num2str(j),' \n']))
    load(files(j).name,"time","u_upstream_avg","v_upstream_avg", ...
        "ubar_upstream_avg","vbar_upstream_avg","z_target", ...
        "on_plat_vel_average_u","on_plat_vel_average_v");
    u_total = cat(2,u_total,u_upstream_avg);
    v_total = cat(2,v_total,v_upstream_avg);
    ubar_total = cat(2,ubar_total,ubar_upstream_avg);
    vbar_total = cat(2,vbar_total,vbar_upstream_avg);
    time_total = cat(2,time_total,time);

    u_p = cat(2,u_p,on_plat_vel_average_u');
    v_p = cat(2,v_p,on_plat_vel_average_v');
end

time_total = time_total - datenum('1900-01-01 00:00:00') + datenum(datetime('0001-01-01 00:00:00'));
time = time_total;
upstream_u = u_total;
upstream_v = v_total;
upstream_ubar = ubar_total;
upstream_vbar = vbar_total;

on_plat_u = u_p;
on_plat_v = v_p;




cd("/Volumes/hyc006/seychelles_upstream_0727/")
save("upstream_velocity_no_tide_his.mat","time","z_target", ...
    "upstream_u","upstream_v","upstream_ubar","upstream_vbar", ...
    "on_plat_u","on_plat_v")


figure(1); clf
plot(time,on_plat_v); hold on
plot(time,vbar_total)
datetick("x","yyyy/mmm","keeplimits")
