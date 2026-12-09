function [x_m, y_m] = lonlat_to_meter_grid(Lon, Lat, lon0, lat0)
%LONLAT_TO_METER_GRID Convert lon/lat grid to local meter coordinates.
%
%   [x_m, y_m] = lonlat_to_meter_grid(Lon, Lat, lon0, lat0)
%
%   Converts longitude and latitude arrays into local Cartesian coordinates
%   in meters, with the origin (0,0) located at (lon0, lat0).
%
%   Inputs:
%       Lon  - longitude array, degrees
%       Lat  - latitude array, degrees
%       lon0 - origin longitude, degrees
%       lat0 - origin latitude, degrees
%
%   Outputs:
%       x_m  - eastward distance from lon0, meters
%       y_m  - northward distance from lat0, meters
%
%   Notes:
%       x_m > 0 means east of lon0
%       y_m > 0 means north of lat0
%
%       This uses a local tangent-plane approximation and is accurate for
%       regional-scale domains.

    % Earth radius [m]
    R = 6371000;

    % Convert degrees to radians
    lon_rad  = deg2rad(Lon);
    lat_rad  = deg2rad(Lat);
    lon0_rad = deg2rad(lon0);
    lat0_rad = deg2rad(lat0);

    % Local Cartesian coordinates
    x_m = R * cos(lat0_rad) .* (lon_rad - lon0_rad);
    y_m = R * (lat_rad - lat0_rad);

end