function variable_in_zgrid = make_data_zgrid(Mygrid, variable, z_target)

if ~isfield(Mygrid,'Bath')
    Mygrid.Bath = Mygrid.h;
    Mygrid.Bath_u = regrid_data2d(Mygrid,Mygrid.Bath,'u');
    Mygrid.Bath_v = regrid_data2d(Mygrid,Mygrid.Bath,'v');
    Mygrid.Bath_psi = regrid_data2d(Mygrid,Mygrid.Bath,'psi');
    Mygrid.cs_r = Mygrid.Cs_r;
    Mygrid.cs_w = Mygrid.Cs_w;
end

% Ensure variable is 4D
sz = size(variable);
if numel(sz) < 4
    sz(4) = 1;
end

% Determine the horizontal grid type
sz_2d = sz(1:2);
if isequal(sz_2d, size(Mygrid.lon_rho))
    bath_use = Mygrid.Bath;
elseif isequal(sz_2d, size(Mygrid.lon_u))
    bath_use = Mygrid.Bath_u;
elseif isequal(sz_2d, size(Mygrid.lon_v))
    bath_use = Mygrid.Bath_v;
elseif isequal(sz_2d, size(Mygrid.lon_psi))
    bath_use = Mygrid.Bath_psi;
else
    error('Size of variable must match one of the known Mygrid fields.');
end

% Determine vertical coordinate system
nz = sz(3);
if nz == length(Mygrid.cs_r)
    cs = Mygrid.cs_r;
elseif nz == length(Mygrid.cs_w)
    cs = Mygrid.cs_w;
else
    error('Vertical dimension of variable does not match cs_r or cs_w.');
end

% Compute z_sigma efficiently using broadcasting
z_sigma = zeros(sz(1), sz(2), nz);
for j = 1:sz(1)
    for k = 1:sz(2)
        z_sigma(j, k, :) = bath_use(j, k) * cs(:);
    end
end

% Preallocate output variable
variable_in_zgrid = zeros(sz(1), sz(2), numel(z_target), sz(4));

% Interpolate each time slice
for t = 1:sz(4)
    fprintf('interp1 for t = %d\n', t);
    variable_in_zgrid(:,:,:,t) = interp_sigma_to_z(variable(:,:,:,t), z_sigma, z_target);
end
