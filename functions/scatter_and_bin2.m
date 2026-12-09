function [edges] = scatter_and_bin2(xdata,ydata,colordata,bin_datanumber,dt_plot);

    if nargin < 5
        dum = 1 : 1 : length(xdata);   
    else
        dum = 1 : dt_plot : length(xdata);
    end

    xdata = xdata(dum);
    ydata = ydata(dum);
    colordata = colordata(dum);
    sortx = sort(xdata);

    edges = sortx(1 : bin_datanumber : length(xdata));
    edges(end) = sortx(end); 

    [N,edges,bin] = histcounts(xdata,edges);
   
    bin_mid = midpoints(edges); bindata = NaN(1,length(N));
    for j = 1 : length(N)
            bindata(j) = mean(ydata(bin == j),"omitmissing");
    end
    hold on
    scatter(xdata,ydata,[],colordata,"filled","MarkerEdgeColor","k");
    plot(bin_mid,bindata,"Color","g","Marker","o","LineWidth",2);
    grid on;
end

