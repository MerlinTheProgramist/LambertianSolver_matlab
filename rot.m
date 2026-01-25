function out = rot(v, axis, angle)
  % Rodrigues' rotation formula 
  out = v*cos(angle) + cross(axis, v)*sin(angle) + axis*dot(axis, v)*(1 - cos(angle));
end
