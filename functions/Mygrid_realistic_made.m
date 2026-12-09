function [Mygrid] = Mygrid_realistic_made(file)

    load('/home/hyc006/Seychelles_proc/GRID_different_region.mat',"RR_ploting_onplat")
    
    % Depth coordinate parameters
    Mygrid.cs_r = ncread(file.name,"Cs_r");
    Mygrid.cs_w = ncread(file.name,"Cs_w");
    Mygrid.pm = ncread(file.name,"pm");
    Mygrid.pn = ncread(file.name,"pn");
    
    Mygrid.Bath       = ncread(file.name,"h");
    Mygrid.lon_rho    = ncread(file.name,"lon_rho");
    Mygrid.lat_rho    = ncread(file.name,"lat_rho");
    Mygrid.mask_rho   = ncread(file.name,"mask_rho");
    
    Mygrid.lon_u      = ncread(file.name,"lon_u");
    Mygrid.lat_u      = ncread(file.name,"lat_u");
    Mygrid.lon_v      = ncread(file.name,"lon_v");
    Mygrid.lat_v      = ncread(file.name,"lat_v");
    Mygrid.lon_psi    = ncread(file.name,"lon_psi");
    Mygrid.lat_psi    = ncread(file.name,"lat_psi");
    
    Mygrid.in_model = Mygrid.lon_rho  >= min(RR_ploting_onplat.lon_rho,[],"all") & ...
        Mygrid.lon_rho  <= max(RR_ploting_onplat.lon_rho,[],"all") & ...
        Mygrid.lat_rho  >= min(RR_ploting_onplat.lat_rho,[],"all") & ...
        Mygrid.lat_rho  <= max(RR_ploting_onplat.lat_rho,[],"all") ;
    
    Mygrid.Bath_u = griddata(Mygrid.lon_rho,Mygrid.lat_rho,Mygrid.Bath,Mygrid.lon_u,Mygrid.lat_u);
    Mygrid.mask_u = logical(griddata(Mygrid.lon_rho,Mygrid.lat_rho,double(Mygrid.mask_rho),Mygrid.lon_u,Mygrid.lat_u));
    Mygrid.Bath_v = griddata(Mygrid.lon_rho,Mygrid.lat_rho,Mygrid.Bath,Mygrid.lon_v,Mygrid.lat_v);
    Mygrid.mask_v = logical(griddata(Mygrid.lon_rho,Mygrid.lat_rho,double(Mygrid.mask_rho),Mygrid.lon_v,Mygrid.lat_v));
    Mygrid.Bath_psi = griddata(Mygrid.lon_rho,Mygrid.lat_rho,Mygrid.Bath,Mygrid.lon_psi,Mygrid.lat_psi);
    Mygrid.mask_psi = logical(griddata(Mygrid.lon_rho,Mygrid.lat_rho,double(Mygrid.mask_rho),Mygrid.lon_psi,Mygrid.lat_psi));
    
    
    Mygrid.rtime = true;
    Mygrid.f = -1.18*10^-5;

end
