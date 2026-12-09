function [var_in_layer] = depth_average_between(Mygrid,var,layer_depth)

z_target = linspace(min(layer_depth),max(layer_depth),50);
var_in_zgrid = make_data_zgrid(Mygrid, var, z_target);

var_in_layer = squeeze(mean(var_in_zgrid,3,"omitmissing"));