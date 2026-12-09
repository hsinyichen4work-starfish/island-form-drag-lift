function [resort_x,resort_y] = closest_point_resort(x_old,y_old,start_pt)

% Initialize output arrays
resort_x = NaN(1,length(x_old));
resort_y = NaN(1,length(y_old));

choosen = false(1,length(x_old));

% find start pt
dis = abs((x_old + 1i * y_old) - (start_pt(1) + 1i * start_pt(2)));
[~,I] = min(dis);
resort_x(1) = x_old(I);
resort_y(1) = y_old(I);
choosen(I) = true;

for j = 2 : length(x_old)
    dis = abs((x_old + 1i * y_old) - (resort_x(j-1) + 1i * resort_y(j-1)));
    dis(choosen) = NaN;
    [~,I] = min(dis);
    resort_x(j) = x_old(I);
    resort_y(j) = y_old(I);
    choosen(I) = true;
end