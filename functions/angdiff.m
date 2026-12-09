function d = angdiff(a, b)
% ANGDIFF  Difference of two angles (a - b) wrapped to [-pi, pi).
%   Replaces the Robotics/Navigation Toolbox function of the same name.
if nargin < 2, b = 0; end
d = mod(a - b + pi, 2*pi) - pi;
end
