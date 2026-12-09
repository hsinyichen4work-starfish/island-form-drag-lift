function [angdiffgrid] = angdiff2d(angle_grid,ref_angle)

for j = 1 : size(angle_grid,1)
    angdiffgrid(j,:) = angdiff(angle_grid(j,:),ref_angle);
end