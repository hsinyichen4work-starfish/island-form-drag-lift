function add_loglog_slope(x_refpoint, y_refpoint, x_ref)

    % Choose a reference point where you want the line to pass through
    x0 = x_refpoint;   % middle x value
    y0 = y_refpoint;                  % adjust this to move the line up/down
    
    % Reference line with slope -1: y = C*x^(-1)
    y_ref = y0 * (x_ref / x0).^(-1);
    
    % Plot reference dotted line
    loglog(x_ref, y_ref, 'k--', 'LineWidth', 1.5)
end