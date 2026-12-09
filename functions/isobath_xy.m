function [resort_x,resort_y] = isobath_xy
 
    load(fullfile(drag_data_dir(), "Mygrid_real.mat"), "Mygrid")

    
    %% 
    % close all;
    figure; clf
    M = contour(Mygrid.lon_rho,Mygrid.lat_rho,double(Mygrid.mask_rho),[1 1]);
    xl = [55.3519   55.5737]; yl = [ -4.8389   -4.5429];
    [INPOLY] = in_rectangular(M(1,:), M(2,:),xl,yl);
    M = M(:,INPOLY);
    small_remove_xl = [55.3527   55.3783]; small_remove_yl = [-4.6736   -4.6529]; 
    [INPOLY] = in_rectangular(M(1,:), M(2,:),small_remove_xl,small_remove_yl);
    M = M(:,~INPOLY);
    small_remove_xl = [55.4891   55.5206]; small_remove_yl = [-4.6454   -4.5832]; 
    [INPOLY] = in_rectangular(M(1,:), M(2,:),small_remove_xl,small_remove_yl);
    M = M(:,~INPOLY);
    small_remove_xl = [55.3914   55.4140]; small_remove_yl = [-4.6875   -4.6675]; 
    [INPOLY] = in_rectangular(M(1,:), M(2,:),small_remove_xl,small_remove_yl);
    M = M(:,~INPOLY);
    small_remove_xl = [55.3725   55.3790]; small_remove_yl = [-4.6405   -4.6363]; 
    [INPOLY] = in_rectangular(M(1,:), M(2,:),small_remove_xl,small_remove_yl);
    M = M(:,~INPOLY);
    small_remove_xl = [55.4841   55.4864]; small_remove_yl = [-4.7609   -4.7588]; 
    [INPOLY] = in_rectangular(M(1,:), M(2,:),small_remove_xl,small_remove_yl);
    M = M(:,~INPOLY);
    [resort_x,resort_y] = closest_point_resort(M(1,:), M(2,:),[55.4406 -4.55687]);

    resort_x = [resort_x resort_x(1)]; resort_y = [resort_y resort_y(1)];
    figure; clf
    plot(resort_x,resort_y,"Color","r")
end