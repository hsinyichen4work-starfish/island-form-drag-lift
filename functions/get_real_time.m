function [time,file_start,file_end] = get_real_time(file)
    dummy = read_roms_variables(file,"ocean_time");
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
    for j = 1 : length(dummy)
        file_start(j) = dummy(j).ocean_time(1)/(60*60*24) + ...
                    datenum(datetime('0001-01-01 00:00:00'));
        file_end(j) = dummy(j).ocean_time(end)/(60*60*24) + ...
                    datenum(datetime('0001-01-01 00:00:00'));
    end
end