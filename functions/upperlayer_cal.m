function [var_upper] = upperlayer_cal(Mygrid,var,upper_layer,if_w)

if nargin < 4
    if_w = false;
end

diff_z = diff(Mygrid.cs_w);
% Ensure variable is 4D
sz = size(var);
if numel(sz) < 4
    sz(4) = 1;
end

% Determine the horizontal grid type
sz_2d = sz(1:2);
if isequal(sz_2d, size(Mygrid.lon_rho))
    bath_use = Mygrid.Bath; mask_use = Mygrid.mask_rho;
elseif isequal(sz_2d, size(Mygrid.lon_u))
    bath_use = Mygrid.Bath_u; mask_use = Mygrid.mask_u;
elseif isequal(sz_2d, size(Mygrid.lon_v))
    bath_use = Mygrid.Bath_v; mask_use = Mygrid.mask_v;
elseif isequal(sz_2d, size(Mygrid.lon_psi))
    bath_use = Mygrid.Bath_psi; mask_use = Mygrid.mask_psi;
else
    error('Size of variable must match one of the known Mygrid fields.');
end

var_upper = upperlayer_calculation(Mygrid,var,upper_layer);