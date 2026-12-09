function plot_island_isobath(Mygrid,isobath,colr)

    if nargin < 3
        colr = [0 1 0];
    end

    hold on
    contour(Mygrid.lon_rho,Mygrid.lat_rho,double(Mygrid.mask_rho),[1 1],"color","k","linewidth",2); 
    [C,h] = contour(Mygrid.lon_rho,Mygrid.lat_rho,double(Mygrid.Bath),isobath, ...
        "color",colr,"linewidth",1,'ShowText','on');
    clabel(C,h,'Color',colr)
end