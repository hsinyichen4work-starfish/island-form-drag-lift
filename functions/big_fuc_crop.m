function [newtime,newtemp] = big_fuc_crop(timedum,tempdum,damp)

    % remove start big fluc
    sw = 1; t = 1;
    while sw == 1
        timemid = timedum(t); 
        % disp(append("start = ",datestr(timedum(1)), ...
        %     " & timecrop --> ",datestr(timemid)))
        dum = find(timedum > timemid - damp & timedum < timemid + damp);
        if (max(tempdum(dum)) - min(tempdum(dum))) < 4
            sw = 0; start_crop = t;
        end
        t = t + 1;
    end
    
    % remove start big fluc
    sw = 1; t = length(timedum);
    while sw == 1
        timemid = timedum(t); 
        % disp(append("end = ",datestr(timedum(end)), ...
        %     " & timecrop --> ",datestr(timemid)))
        dum = find(timedum > timemid - damp & timedum < timemid + damp);
        if (max(tempdum(dum)) - min(tempdum(dum))) < 4
            sw = 0; end_crop = t;
        end
        t = t - 1;
    end
    newtime = timedum(start_crop : end_crop);
    newtemp = tempdum(start_crop : end_crop);
end