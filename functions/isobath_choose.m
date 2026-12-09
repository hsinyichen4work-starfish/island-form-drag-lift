function [ISO_DATA] = isobath_choose(Mygrid, iso_bath, realistic)

near_island_box = [-4.55 -4.825; 55.35 55.6];  % [lat_min, lat_max; lon_min, lon_max]
mid_lat = -4.6741; mid_lon = 55.4857;

ISO_DATA.IOBATH_CHOOSE = iso_bath;
ISO_DATA.RAEL = realistic;

for b = 1:length(iso_bath)
    [contour_data, ~] = contour(Mygrid.lon_rho, Mygrid.lat_rho, Mygrid.Bath, iso_bath(b) * [1 1]);
    contour_data(:,1) = [];  % Remove header info
    if realistic
        in_box = contour_data(1,:) > near_island_box(2,1) & contour_data(1,:) < near_island_box(2,2) & ...
                 contour_data(2,:) < near_island_box(1,1) & contour_data(2,:) > near_island_box(1,2);
        isobath{b} = contour_data(:, in_box);
    else
        isobath{b} = contour_data;
    end
    angles = angle((isobath{b}(1,:) - mid_lon) + 1i * (isobath{b}(2,:) - mid_lat));
    [~, shift_idx] = max(angles);
    ISO_DATA.isobath{b} = [isobath{b}(:, shift_idx+1:end), isobath{b}(:, 1:shift_idx)];

    for j = 1:length(contour_data)
        [~, ISO_DATA.c_lon{b}(j)] = min(abs(Mygrid.lon_rho(:,1) - contour_data(1,j)));
        [~, ISO_DATA.c_lat{b}(j)] = min(abs(Mygrid.lat_rho(1,:) - contour_data(2,j)));
    end
end
