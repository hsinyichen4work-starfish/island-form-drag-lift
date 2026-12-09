function [var_upperlayer] = upperlayer_calculation(Mygrid,var,uppper_layer)

z_target = 0 : -1 : uppper_layer;
var_in_zgrid = make_data_zgrid(Mygrid, var, z_target);

var_upperlayer = squeeze(mean(var_in_zgrid,3,"omitmissing"));