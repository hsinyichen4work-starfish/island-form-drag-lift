function [v_proj, v_prin]= project_vector_to_line(v, P1, P2)
% Project vector v onto direction defined by P1->P2
% Inputs:
%   v  - [x, y] vector to project
%   P1 - [x1, y1] first point on line
%   P2 - [x2, y2] second point on line

    d = P2 - P1;
    d_hat = d / norm(d);        % unit direction
    v_proj = dot(v, d) / dot(d, d) * d;
    v_prin = dot(v,  d_hat);

end