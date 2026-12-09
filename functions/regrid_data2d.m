function variable_regrid = regrid_data2d(Mygrid, variable, target_grid)
% Regrid 2D ROMS variable to a specified target grid using bilinear interpolation.
%
% Inputs:
%   Mygrid      - Struct containing ROMS grid fields (lon_rho, lon_u, etc.)
%   variable    - 2D variable to regrid
%   target_grid - String: 'rho', 'u', 'v', or 'psi'
%   fillmiss    - Logical: whether to fill missing values using linear interpolation
%
% Output:
%   variable_regrid - Regridded variable on target grid

    % Determine source grid
    if isequal(size(variable), size(Mygrid.lon_rho))
        lon_use = Mygrid.lon_rho; lat_use = Mygrid.lat_rho;
    elseif isequal(size(variable), size(Mygrid.lon_u))
        lon_use = Mygrid.lon_u; lat_use = Mygrid.lat_u;
    elseif isequal(size(variable), size(Mygrid.lon_v))
        lon_use = Mygrid.lon_v; lat_use = Mygrid.lat_v;
    elseif isequal(size(variable), size(Mygrid.lon_psi))
        lon_use = Mygrid.lon_psi; lat_use = Mygrid.lat_psi;
    else
        error('Variable size does not match any known grid in Mygrid.');
    end

    % Determine target grid
    switch lower(target_grid)
        case 'rho'
            lon_tar = Mygrid.lon_rho; lat_tar = Mygrid.lat_rho;
        case 'u'
            lon_tar = Mygrid.lon_u; lat_tar = Mygrid.lat_u;
        case 'v'
            lon_tar = Mygrid.lon_v; lat_tar = Mygrid.lat_v;
        case 'psi'
            lon_tar = Mygrid.lon_psi; lat_tar = Mygrid.lat_psi;
        otherwise
            error('Target grid must be one of: ''rho'', ''u'', ''v'', or ''psi''.');
    end

    % Perform 2D interpolation
    variable_regrid = griddata(lon_use, lat_use, variable, lon_tar, lat_tar, 'linear');

end
