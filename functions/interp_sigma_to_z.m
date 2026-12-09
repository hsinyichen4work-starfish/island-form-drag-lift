function data_z = interp_sigma_to_z(data, z_sigma, z_target)
% data, z_sigma: size [nx, ny, nz]
% z_target: vector of desired depth levels (e.g. [0, -10, -20, ...])
% data_z: size [nx, ny, length(z_target)]

[nx, ny, nz] = size(data);
nz_new = length(z_target);
data_z = NaN(nx, ny, nz_new);

parfor i = 1:nx
    for j = 1:ny
        z_col = squeeze(z_sigma(i,j,:));
        d_col = squeeze(data(i,j,:));

        % Only interpolate if there are enough valid points
        if all(isnan(z_col)) || sum(~isnan(z_col)) < 2
            continue;
        end

        % Remove NaNs before interpolation
        valid = ~isnan(z_col) & ~isnan(d_col);
        if sum(valid) < 2
            continue;
        end

        z_valid = z_col(valid);
        d_valid = d_col(valid);

        % Interpolate to target z (if within range)
        data_z(i,j,:) = interp1(z_valid, d_valid, z_target, 'spline', NaN);
    end
end
