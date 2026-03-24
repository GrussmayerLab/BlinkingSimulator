function Xi = angles_to_waypoints(alpha0, angles, vsteps, start_pos)
% Reconstruct waypoint array from angle sequence.
%
% Inputs:
%   alpha0    scalar, initial orientation [rad]
%   angles    [1 x N], turn angle at each step [rad]
%   vsteps    [1 x N], step size at each step [um]
%   start_pos [2 x 1], starting position [um]
%
% Output:
%   Xi        [2 x 1 x (N+1)], waypoints in same format as microtubules.m

vni = [cos(alpha0); sin(alpha0)];
Xni = start_pos;
Xi  = start_pos;  % first waypoint is the start

for k = 1:numel(angles)
    R   = [cos(angles(k)), -sin(angles(k)); sin(angles(k)), cos(angles(k))];
    vni = R * vni;
    Xni = Xni + vni * vsteps(k);
    Xi  = cat(3, Xi, Xni);
end
end
