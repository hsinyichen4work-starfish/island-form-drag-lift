function file_reach = get_file_reach(file,time_peiord)

    dummy = read_roms_variables(file,"ocean_time");
    call_file = false(1,length(file));
    for j = 1 : length(file)
        time_dum = dummy(j).ocean_time/(60*60*24) + ...
                        datenum(datetime('0001-01-01 00:00:00'));
        if ~isempty(find(time_dum > min(time_peiord) & time_dum < max(time_peiord)))
            call_file(j) = true;
        end
    end
    
    file_reach = find(call_file);
end