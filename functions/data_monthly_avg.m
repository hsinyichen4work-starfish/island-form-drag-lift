function monthly_avg_data = data_monthly_avg(time,data)

    yr = year(time); mth = month(time);
    
    start_month = [year(min(time)),month(min(time))];
    end_month = [year(max(time)),month(max(time))];
    
    mk_month_array = reshape(unique(mth) *ones(1,length(unique(yr))),1,[]);
    mk_year_array = sort(reshape(unique(yr) *ones(1,12),1,[]));

    if length(mk_month_array) > 12 
        if ~isempty(find(mk_month_array(1:12) < start_month(2)))
            dum = find(mk_month_array(1:12) < start_month(2));
            mk_month_array(dum) = [];
            mk_year_array(dum) = [];
        end
        
        if ~isempty(find(mk_month_array(end-11 : end) > end_month(2)))
            dum = find(mk_month_array(end-11 : end) > end_month(2));
            mk_month_array(end-12+dum) = [];
            mk_year_array(end-12+dum) = [];
        end
    else
        if ~isempty(find(mk_month_array < start_month(2)))
            dum = find(mk_month_array < start_month(2));
            mk_month_array(dum) = [];
            mk_year_array(dum) = [];
        end
        
        if ~isempty(find(mk_month_array > end_month(2)))
            dum = find(mk_month_array > end_month(2));
            mk_month_array(end-12+dum) = [];
            mk_year_array(end-12+dum) = [];
        end
    end


    if length(size(data)) == 4
        monthly_avg_data = NaN(size(data,1),size(data,2), ...
            size(data,3),length(mk_month_array));
        for j = 1 : length(mk_month_array)
            dum = yr == mk_year_array(j) & mth == mk_month_array(j);
            monthly_avg_data(:,:,:,j) = mean(data(:,:,:,dum),4);
        end
    elseif length(size(data)) == 3
        monthly_avg_data = NaN(size(data,1),size(data,2), ...
            length(mk_month_array));
        for j = 1 : length(mk_month_array)
            dum = yr == mk_year_array(j) & mth == mk_month_array(j);
            monthly_avg_data(:,:,j) = mean(data(:,:,dum),3);
        end
    end
end