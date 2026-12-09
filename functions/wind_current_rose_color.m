function wind_current_rose_color(udum,vdum,edges,colorvar,cl,cmap)
% WIND_CURRENT_ROSE_COLOR  Polar histogram (rose) of vector directions, with
% each direction bin coloured by the mean of COLORVAR in that bin.
%   wind_current_rose_color(u, v, edges)                    plain rose
%   wind_current_rose_color(u, v, edges, colorvar, cl, cmap)
%     u, v     : vector components (direction = angle(u + i v), CCW from east)
%     edges    : bin edges in radians
%     colorvar : value averaged in each bin to set its colour (e.g. speed)
%     cl       : [min max] colour limits (default: range of colorvar)
%     cmap     : colormap, N x 3 (default: parula)
% From phd_island_wake/matlab_tool/check_stable_use/plot/wind_current_rose_color.m

if nargin < 4; colorvar = [];  end
if nargin < 5; cl = [min(colorvar(:)) max(colorvar(:))]; end
if nargin < 6; cmap = colormap('parula'); end

theta = angle(udum + 1i * vdum);
if isempty(colorvar)
    polarhistogram(theta,edges);
else
    [~,~,bin] = histcounts(theta,edges);
    buni = unique(bin);
    for j = 1 : length(buni)
        dum = find(bin == buni(j)); val_co = mean(colorvar(dum));
        if val_co >= cl(1) && val_co <= cl(2)
            color_represent = interp2(repmat(1:1:3,size(cmap,1),1), ...
                repmat(linspace(cl(1),cl(2),size(cmap,1))',1,3), ...
                cmap,[1 2 3],val_co*[1 1 1]);
        elseif val_co < cl(1)
            color_represent = cmap(1,:);
        else
            color_represent = cmap(end,:);
        end
        polarhistogram(theta(dum),edges,'FaceColor',color_represent)
        hold on;
    end
    hold off
end
